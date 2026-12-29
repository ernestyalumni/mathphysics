# YM-SEED71qvzxnv. Further high-shell coefficients with a quartic Jacobian

## Result and status

Use NP (SEED71qvzxnp) for the high, middle and soft variables and NQ (SEED71qvzxnq) for the centered Gaussian expansion. Take the ordinary periodic four-dimensional fundamental SU(2) chart in NA and MJ. Write \(W=\prod_iN_i,\ b\le N_i\le2b,\ d=b^{-1},\ \rho_p^2=\sum_i|1-e^{ip_i}|^2,\ \rho_\infty(p)=\max_i|1-e^{ip_i}|\). The zero-mean ordinary co-closed slice has high subspace \(H:\rho_\infty\ge R\), with \(d\le R\le1/4\). Use the full Wilson price \(S_a(u)\) in the chart \(e^u e^a\), and the weighted Taylor polynomial \(j^{[4]}_a(u)\) of the full log chart Jacobian at zero. A field has weight one and a constant angle has weight two. Equivalently one can retain all ordinary degrees through four and remove the extra weighted terms as in §5. We keep every constant column. All numerical powers below are estimates on coefficients at zero field and angle.

For the ordinary high integral, set \(\varepsilon=\lambda^2,\ u=\lambda x,\ a=\lambda^2 A_0\), with \(x\) strictly below R, \(\|x\|_\infty\lesssim_L R,\ |A_0|\lesssim_L1\). A logarithmic subscript allows fixed powers of \(\log(2b)\) and \(\log(2/\lambda)\). Extract the formal coefficients of its scaled negative log, i.e. the negative log of the high integral with exponent \(-S_a/\lambda^2+j^{[4]}_a\). Include powers of \(\lambda\) in the coefficients. The fixed-box interpretation is the Gaussian expansion at zero followed by collecting the prescribed formal grades in \(\lambda\). Test the gradient against one projected low coordinate and the Hessian against two arbitrary counting-unit low fields.

**Conjectured**, conditional on the following paper **Source-claims**. For any fixed truncation grade \(N\ge7\), the following bounds hold for each grade up to N, uniformly in x as above.
\[
\begin{array}{c|ccc}
 &n=5&n=6&7\le n\le N\\ \hline
 \text{coordinate}& O_L(\lambda^5 R^2)&O_L(\lambda^6 R)&O_L(\lambda^n R^{7-n})\\
 \text{Hessian}& O_L(\lambda^5 R)&O_L(\lambda^6)&O_L(\lambda^n R^{7-n})
\end{array}                                                        \tag{1}
\]
The estimates hold separately after collecting a fixed number p of x inputs and a fixed number of angular inputs. They also hold for the **retained Gaussian scalar terms** of NP §§4–5 with that recursion stopped above N. No thin-layer average of x is needed. All constants may depend on N. In particular there is no summation of an infinite asymptotic series.

**Inputs.** We use the full ambient small-momentum bounds of NA §4 (11) before stationary substitution, including the mixed product angle bound, the rooted sums through order four for MJ (3) in NA §2, the sharp dyadic first norms in NA §4 and the finite Gaussian identities of NQ §1 and NN §1. These are coefficient inputs. We make no assumption on a two- or three-loop pressure constant and use no higher Jacobian derivative. A signed fourth-grade estimate such as NL is still needed when applying (1) to the lower orders. The argument below gives no bound on the direct determinant remainder, the non-Gaussian terminal terms or the original chart placement.

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git ls-tree -r --name-only 917df1149 "$N" | grep -E '/YM-(R(369|373)-|SEED71qvzx(mj|n[ahk-t])-)'
~~~

### 1. Rooted norms and shell operations

Fix the maximum orders required for the chosen N. A tensor of v link arguments and q constant angular arguments is evaluated on the q unit tuples. For \(v\ge2\) its rooted norm is the maximum, over any one link slot held fixed, of the sum of absolute entries over all the others. All fields in this convention use counting measure. We allow smooth multipliers equal to one on the required input supports in **each** link slot, with a fixed larger support. For scale s the input support is \(\rho\le Cs\) for any prescribed fixed C. At large s the entire grid may be taken. Use smooth periodic restrictions with first norm \(O(1)\), and first differences of first norm \(O(s)\). Multipliers restricted sharply to rectangular bands, including the transverse projections off zero, have polylogarithmic first norm by NA and its references. Whenever a conclusion is used in another estimate the fixed support multiple may be increased. Only finitely many such increases occur.

A bound in this norm gives the same bound on two counting-unit tests and the product of the other maximum norms by the row and column Schur bound. One low projected coordinate costs a logarithmic factor in first norm. Pairing a tree of rooted tensors along translation kernels multiplies the rooted costs and the first norms of the kernels. For a single cycle with at least one external link mark, break any edge and bound that edge by its maximum entry. Then sum the resulting tree from its marked root. This includes a self-edge at a tensor and does not cost a volume factor. For example a differentiated trace with one tensor and one kernel has two internal indices, both summed in the rooted norm of the tensor after the kernel maximum is taken. The angular inputs are evaluated as constants and are never used as roots.

As in NQ §2, open high modes from large to small in rectangular dyadic shells, down to exactly R. At stage s keep the previous modes unpenalized and apply \(P=(\xi^{-1}-1)\rho_p^2 I\) to the current shell for \(0<\xi\le1\). Let
\[
 G=(S_a''(u)|_{\rm active}+P)^{-1},
\]
extended by zero, with dots denoting the \(\xi\) derivative. At the origin an undifferentiated G segment at a radius comparable to s has first norm \(O_L(s^{-2})\) and maximum entry \(O(s^2)\) after localizing to that scale. So does a dotted segment, which is already on the current shell. In any derivative of \(\dot G\) split into inverse chains by the ordinary inverse rule and dot one segment. At zero the new segment has weight one on that shell. There is no negative power of \(\xi\) in the resulting products. Every segment in a cycle containing that dotted segment has frequency \(O(s)\) if all its external link inputs have frequency \(O(s)\). Each is active and hence has frequency bounded below by a fixed multiple of s. This is an exact Fourier support statement by translation invariance **before** taking absolute values. It allows insertion of smooth localizers on every segment and every incident tensor slot without a Fourier first norm on any input field.

Write \(m=v+q\) for total marks. A bare action Hessian with l additional marks costs \(O_L(s^{2-l})\) in rooted norm on the indicated low supports. For \(l=0\) use two differences. For \(l=1\) use the vanishing of the cubic on constant inputs, including the constant-angle variant by the fourth-order start of the price on constant tuples. Translate finite stencils and put a difference on one of the supported link slots. For \(l\ge2\) boundedness of local jets is enough. A chain of G with l marks therefore costs \(O_L(s^{-2-l})\) when every segment uses its first norm. Breaking the dotted segment gains four powers of s relative to that price.

### 2. The centered coefficients with high external marks

With the same source J and regulator as NQ (2), but at \(S_a,j^{[4]}_a\), write
\[
    \Gamma=-\varepsilon\log I
           = F_0+\sum_{j\ge1}\varepsilon^j F_j,\qquad
    F_0=S_a,\qquad F_1=\tfrac12\log\det G^{-1}-j^{[4]}_a
                                                                    \tag{2}
\]
using the determinant on the active space. Thus \(F_2=-B,\ F_3=-C\) in NQ. As there, centering imposes \(E v_{\rm active}=0\) on the fluctuation added to the external u. At a fixed lattice translating that variable proves \(\Gamma'_{\rm active}=J\) and \(\dot\Gamma=\varepsilon\operatorname{Tr}((\Gamma''+P)^{-1}\dot P)/2\), through all fixed orders. Vacuum constants independent of u may diverge at a switch in \(F_1\). Its marked derivatives and the higher centered coefficients extend by deleting the lines of zero covariance, by the finite Wick and source recursion in NQ §2. The following identity for \(j\ge2\) follows by expanding the last inverse, giving
\[
 \dot F_j=\frac12
 \sum_{\substack{a\ge1,\ j_i\ge1\\ \sum_i j_i=j-1}}
 (-1)^{a+1}\operatorname{Tr}\!\left(
        \dot G F_{j_1}'' G F_{j_2}''\cdots G F_{j_a}''\right).       \tag{3}
\]
The sum is ordered. Each double prime is in the active field variables and the angular parameter is held fixed in (3). The signs follow from \(\dot G=-G\dot P G\). Each occurrence of \(F_{j_i}\) is at the same partially opened stage, at the prescribed u, before taking the external derivatives. In particular it is a centered derivative on its two active arguments.

Define
\[
       \gamma_0=\gamma_1=0,\qquad
       \gamma_j=2\lfloor j/2\rfloor\quad(j\ge2).
\]
For \(v\ge2,\ m=v+q\) and stage w the rooted norms satisfy
\[
\begin{split}
 \|\partial_u^v\partial_a^q F_j(0,0)\|_{\rm root,w}
             &\lesssim_L w^{4-m-\gamma_j},\\
 \|\partial_u^v\partial_a^q F_j(0,0)\|_{\rm root,w}
             &\lesssim_L \max(1,w^{4-m-2\lfloor(j-1)/2\rfloor}),
                                                     \qquad j\ge2 . \tag{4}
\end{split}
\]
The argument allows arbitrary supported link slots, including those in the active space. For \(F_0\) the first row follows from the bare estimates. For \(F_1\) in degrees two and three use NA (11) for the direct determinant. These are the two field marks, the three field marks, and two field marks with one angle. The quartic prescription retains them exactly. Partial opening changes only action cycles having a line on that shell. Every other line is then at its scale and the count below applies there. For \(m\ge4\) sum the action cycle on its maximal scale \(h\gtrsim w\). Every active line is comparable to h, since either \(h=O(w)\) or the other lines differ from it by only \(O(w)\) in momentum. A cycle of A lines with l single-mark vertices costs \(O_L(h^{4-2A+l})\) by breaking a maximal line and using the single-mark gain. Since \(2A-l\le m\), the sum costs \(O_L(w^{4-m})\). At degree four the retained Jacobian tensors have rooted sum \(O_L(1)\) by NA §2. Above four they are zero. All these bounds hold in the ambient link variables, before projecting the legs incident to any active propagator.

For the induction apply m derivatives to (3) on a shell \(s\gtrsim w\) on the way to stage w. Each child with \(l_i\) additional derivatives costs \(O_L(s^{2-l_i-\gamma_{j_i}})\) since it has two further active link slots. If the inverse chains carry r further marks in total, their combined first-norm price is \(O_L(s^{-2a-r})\), with a the number of children. Break the unique dotted segment and use §1. The total cost on that shell is at most
\[
     O_L\!\left(s^{4-2a-r}
       \prod_i s^{2-l_i-\gamma_{j_i}}\right)
      =O_L\!\left(s^{4-m-\sum_i\gamma_{j_i}}\right).                \tag{5}
\]
Every inverse with several extra derivatives has only finitely many splittings at fixed order. The statement about active frequencies applies even with differentiated children because each such tensor conserves the sum of its external momenta. The tori and all exceptional zero-angle columns are those of NA.

The sum of the child losses is at most \(2\lfloor(j-1)/2\rfloor\) since \(\sum_i j_i=j-1\). Integrating the partial weights and summing scales proves the second row of (4). It implies the first for \(j\ge2\), since \(4-m-\gamma_j\le0\) there. There is no constant of integration for \(j\ge2\) before opening any fields. This induction uses successively up to two more free link slots at lower loop index. For a fixed requested \(m,j\) all orders used have at most \(m+2j\) slots and the choice of support multiples in §1 is finite.

### 3. Return to the ordinary integral

At the final \(P=0\) and fixed box, write \(\mathcal F(p,a)\) for \(-\varepsilon\) times the log of the ordinary integral at an unscaled field p below R. The same normalization as in NQ can be used, up to constants independent of the fields. The exact formal prescription is
\[
 \mathcal F(p,a)=\Gamma(p+y(p,a),a),\qquad
       P_H\Gamma'_u(p+y(p,a),a)=0,\qquad y(p,a)\in H .             \tag{6}
\]
Indeed the mean of the high variable of the ordinary integral is y. Shift the integration variable by this mean, so it has zero mean fluctuation and zero source. Conversely the centered source is the projected derivative of \(\Gamma\). Shifts of a sufficiently small fixed ball have exponentially small boundary terms for these local jets. Equivalently solve for y as a formal series about \(p=a=\varepsilon=0\). The linearization is \(D|_H\), invertible on the fixed lattice. Translation gives \(y(0,a)=0\) and \(y'_p(0,a)=0\) in all formal orders. No background-dependent cutoff is used.

Let \(\mathcal F_j\) be the coefficient of \(\varepsilon^j\). An ordinary derivative of order \(m=v+q,\ v\ge2\), is a sum of trees of centered vertices \(F_{j_i}\) with \(\sum j_i=j\) and edges \(P_H D^{-1}\). To see this directly, solve for y in (6) by writing \(y=-P_H D^{-1}(\Gamma'_u-Dy)\), where only the bare high linear term in y has been removed inside the parentheses. Each substitution inserts the next vertex. Terms with only one field at a vertex vanish on an internal line since angular inputs are constant. The bare quadratic high term is removed in this iteration and the bare quadratic coupling of a low argument and a high line is zero. Positive-loop quadratic vertices are retained, and each consumes at least one unit of j. Therefore at any fixed v, q and j this expansion is finite. In the final substitution into \(\Gamma\) one may leave the quadratic root in place, even when it joins two high branches. There is no division by a determinant in (6).

Every internal edge has frequency equal to the sum, up to sign, of the external link frequencies on one side. All these frequencies are \(O(R)\), with constants depending on the fixed order. Insert smooth restrictions on every tensor slot and on every edge before taking absolute values. Then even an edge crossing the sharp boundary by an arbitrarily small amount has first norm \(O_L(R^{-2})\), by the rectangular multiplier on \(R\le \rho_\infty\le C R\). There is no use of a first norm of **Fourier coefficients** of x. The estimates concern first norms of the convolution kernels in position space. No small support fraction at the boundary is required.

With a tree of h vertices, the sum of their total valences including angles is \(m+2(h-1)\). Applying (4) and the edge bound gives
\[
 \begin{split}
  \|\partial_p^v\partial_a^q\mathcal F_j(0,0)\|_{\rm root,R}
    &\lesssim_L R^{-2(h-1)}
          R^{4h-m-2(h-1)-\sum_i\gamma_{j_i}}\\
    &\lesssim_L R^{4-m-2\lfloor j/2\rfloor}.                       \tag{7}
 \end{split}
\]
In particular the count is independent of how many edges lie just above R. If \(v\le3\), every edge would isolate at most one low link input on some side, forcing an absent frequency. Thus only the centered vertex contributes, and for \(j\ge2\) the second row of (4) applies directly. This vanishing is asserted on the actual low test space. If using smooth extensions wider than R, impose it before extending any nonzero term.

### 4. Powers at the observations

To avoid reusing p for two different objects write P for the number of extracted x inputs in this section. There are \(l=1,2\) original marks and \(v=l+P\) field inputs in all. An isolated coordinate with \(P=0\) vanishes by translation on the mean-zero space. For all other terms \(v\ge2\). In \(\lambda^{-2}\mathcal F(\lambda x,\lambda^2 A_0)\) the grade is
\[
       n=2j-2+l+P+2q .
\]
The contribution in (7), including all x inputs, is
\[
      O_L\big(\lambda^n R^{4-l-q-2\lfloor j/2\rfloor}\big).
                                                                    \tag{8}
\]
With \(v\le3\) and \(j\ge2\) the refined bound is
\[
      O_L\big(\lambda^n R^{\min(P,\ 4-l-q-2\lfloor(j-1)/2\rfloor)}\big).
                                                                    \tag{9}
\]
At \(v\le3,\ j=0\), the sole bare action vertex is bounded even when the exponent in (8) would be negative.

Here are the power comparisons in detail. Add n to the R exponent in (8). The result is
\[
                  2+P+q+2\lceil j/2\rceil.
\]
For \(v\ge4,\ n\ge7\) one has \(P\ge2\) and
\[
 P+q+2\lceil j/2\rceil\ \ge\ \left\lceil (n+2-l+P)/2\right\rceil
                               \ \ge\ 5 .
\]
At \(l=1,\ v\ge4,\ n=5,6\) the same bound gives at least 5 since \(P\ge3\). For \(l=2,\ v\ge4,\ n=5,6\) it gives at least 4. These are exactly the needed inequalities.

For \(v\le3,\ j\ge2\) formula (9) gives, after adding n, the minimum of \(n+P\) and \(2+P+q+2j-2\lfloor(j-1)/2\rfloor\). The first is at least 7 at coordinate grades 5 and 6, since \(P>0\) and at grade five P is even. At Hessian grade five it is at least 6 since P is odd. For \(j=2,3\) the second number is \(6+P+q\). The case \(P=q=0\) here can occur among the stated grades only at Hessian grade six. At \(j\ge4\) the second number is at least 8. At \(v\le3,\ j=0\) simply use \(n+P\). For \(j=1\), (8) gives \(4+P+q\) after adding n. This is at least 7 for \(n\ge7\) and also for the two coordinate grades since \(n=l+P+2q\) and \(P>0\) in the coordinate case. It is at least 6 for the two Hessian grades. This proves (1) for the full formal coefficients. In particular there is no unresolved grade-eight term from a two-x bridge.

### 5. What can be dropped from the Gaussian recursion

NP §4 uses the direct coordinate and both covariance inputs through grade four, the mean Hessian through grade six in the action and grade four in the determinant, and inserted scores through grade four. The ordinary scalar Gaussian terms in that prescription need not be the entire formal coefficient. We check that this distinction is harmless for (1).

At the fixed box take the full action and \(j^{[4]}\) in (2), including all orders of the exponential of the truncated log. The identities NN (3) are coefficientwise Gaussian integration by parts for these polynomials, after Taylor expansion through any fixed target grade N. Equivalently use the localized integral and the fixed-box expansion in §1 of NQ. Prior to truncating the original observations and the inserted scores, the sum at each grade is exactly the coefficient in (6) divided by \(\varepsilon\) in the scaled variables, with the minus sign of the covariance retained. The terms lost by NP are precisely a subset of the Gaussian scalar branches containing at least one original or inserted vertex of grade **at least five**. There is no need to identify a branch with a particular centered diagram. We estimate the discarded branches in absolute value.

For clarity the Gaussian branch count is given here. Condition on all scalar interpolation parameters of NN (3) and pair the remaining Gaussian fields. The resulting graph is connected, each line carrying a high G times a scalar of modulus at most one. An original covariance branch joins its components once. All grade-one vertices are the bare cubic after removal of one-slot terms. First restrict the extracted fields and tests to the required low supports. A bridge with fewer than two external link inputs on one side vanishes by translation and high support. At a dyadic threshold retain the large lines and write C for the number of components, e for the number of smaller edges, and u for the number of grade-one vertices with no large incidence. The rooted absolute sum on a spanning tree chosen largest edges first uses first norms on tree lines and maximum entries on all other lines. Each grade-one vertex gains its largest incident scale, allowing R for the low inputs, by moving a difference in its stencil to an incident kernel. A kernel can carry differences at both ends. Thus the cumulative inverse power at this threshold is \(4(C-1)-2e-u\), as in NP §5. All other vertices have bounded rooted norms, including any retained determinant vertices since their ordinary degrees are at most four.

For \(C\ge2\), a component consisting of a lone grade-one vertex with a large self-loop has no external input and only one connecting edge. That edge carries zero, so the branch is absent. Every other component costs at least two units of grade unless it is a single vertex counted by u. A component containing the omitted vertex costs at least five. Consequently \(n\ge2C-u+3\) and the exponent is at most \(n-5\) using \(e\ge C-1\). When the full graph has no bridge, \(e\ge C\) for \(C\ge2\), giving \(n-7\). At \(C=1\) the exponent is nonpositive. After dyadic summation the cost of such a discarded term is at most
\[
    O_L\big(\lambda^n R^{P-\max(0,n-5)}\big),\qquad
    O_L\big(\lambda^n R^{P-\max(0,n-7)}\big)
                            \quad\text{when }v\le3.                \tag{10}
\]
At \(v\ge4\) use \(P\ge2\), and \(P\ge3\) on a coordinate. At \(v\le3\) use \(P>0\) for a coordinate, with P even at coordinate grade five and odd at Hessian grade five. This proves (1) also after all the omissions. The same reasoning allows retaining the ordinary quartic Taylor polynomial of the log Jacobian, since every extra monomial has weighted grade at least five and bounded rooted norm. The argument does not extend (10) to a nonpolynomial remainder in the true law.

### 6. Limits for the high and middle integrations

For \(\lambda\ll R\) by a fixed power, the finite sums in (1) from grade five cost \(O_L(\lambda^5 R^2)\) for the coordinate and \(O_L(\lambda^5 R)\) for the Hessian. From grade six onward the Hessian sum costs \(O_L(\lambda^6)\). These estimates hold before averaging in the middle law. They survive averaging as long as the support or the required fixed maximum moments of x obey \(\|x\|_\infty=O_L(R)\). In the powers of NP with \(\sigma<c<\zeta<1\), \(R=\lambda^\zeta,\ r=\lambda^{1+c},\ d\asymp\lambda^{2+\sigma},\ \theta=d/\lambda\), the corresponding exponent margins are
\[
 \begin{array}{c|c}
 \lambda^5 R^2/(\theta r^2)&2+2\zeta-\sigma-2c\\
 \lambda^5R/d^2&1+\zeta-2\sigma\\
 \lambda^6/d^2&2-2\sigma .
 \end{array}
\]
Each is strictly positive. For the soft–middle entry \(\lambda^5R/(\lambda dR)\) the margin is \(2-\sigma\). The fourth and lower grades retain their separate signed expansions. Nothing here requires that the actual NP conditional estimates already hold in this larger exponent range.

In particular the existing terminal price \(O_L(\lambda^6/R)\) for a nonpolynomial score insertion in NP (12) would still require \(2-2\sigma-\zeta>0\) at the Hessian, and the first coordinate price \(O_L(\lambda^5)\) there would require \(2-\sigma-2c>0\). The direct covariance and determinant prices and the high mean hypothesis also remain distinct from (1). At a fixed target \(\zeta<1\), the purely polynomial true terminal charge in NP (11) can formally be put beyond a prescribed power by increasing the fixed stopping grade, provided its endpoint and integration-by-parts hypotheses are available at that grade. The comparison in this note requires those hypotheses separately. It isolates a signed finite-coefficient estimate, without an assertion about the spectrum or the continuum limit.

## Appendix A. Center the residual before estimating the high mean

This separate observation removes the constraint \(\lambda^2\ll R^3\) from the **first high-mean bootstrap** in NP §1. Here j returns to the genuine log Jacobian. Assume \(\lambda\ll R\), \(R\to0\), \(|a|\lesssim d\lesssim\lambda^2\), \(\|x\|_\infty\lesssim_L R\), and the chart bounds of NP §1 on the segment from zero to x at fixed a. In particular use the complement inverse bound in NA (5) and the high conditional Hessian lower bound \(D/2\). These follow there from the deterministic chart bounds when the complement parameter \(\epsilon+\lambda R L^{12}/r+c_*\) is small, the input radius is \(o(R)\) in the unscaled field and \(\lambda\ll R\). As in NP assume polynomial periods and strict power margins for logarithmic costs. Write E in this appendix for the **actual high conditional** expectation.

Use \(G=P_H D^{-1},\ A=G^{1/2},\ \mathcal U=\nabla_y V-Dy\),
\[
 T(Y)=G S_0^{(3)}[x+Y,x+Y,\cdot]/2,\qquad
 \mathcal U_2^+=\mathcal U-\lambda P_H S_0^{(3)}[x+y,x+y,\cdot]/2,\qquad
 B=G\mathcal U=\lambda T(y)+G\mathcal U_2^+ .
\]
The estimates are
\[
  \|E y\|_\infty\lesssim_L\lambda,\qquad
  \sup_i\|B_i\|_{L^p}\lesssim_{L,p}\lambda,\qquad
  \sup_{i,\,0\le u\le1}
      \|T_i(u y+\sqrt{1-u^2}\,y_G)\|_{L^p}\lesssim_{L,p}1,           \tag{A1}
\]
for each fixed finite p, with \(y_G\) an independent copy from \(N(0,G)\). No supremum of the random T entries is asserted.

Temporarily assume \(\|E y\|_\infty\le R\). The convex centered linear tails from NP §1 and the bounded diagonal of G give maximum norm \(O_L(1)\) for y in each fixed moment. Since \(R/\lambda\) grows by a power, integrating by parts at the fixed degrees below incurs a superpolynomially small error by the inner cutoff used in that section. We suppress these errors throughout. The centered norm estimate NP (3) applies also on the product with the independent Gaussian. All constants in this argument can be chosen uniformly along the segment to x.

First the genuine determinant has the following pointwise first Taylor bound on this chart. Put \(v=\lambda(x+y)\), \(s_*=|a|+\|v\|_\infty\). For a coordinate derivative in v,
\[
 \partial_i j_a(v)=\partial_i j_0(0)
      +\partial_i\partial_a j_0(0)[a]
      +\partial_i\nabla_v j_0(0)[v]+O_L(s_*^2).                    \tag{A2}
\]
The two angle-only fields on the right are constant across sites and vanish on \(P_H\). The v-linear matrix has uniformly polylogarithmic absolute row sums. To check this directly, use MJ (3) at the origin. The local log determinant is diagonal in links. The nonlocal terms in the second jet are a one-vertex trace or a two-vertex trace, with at most two kernels of MJ §1. For the latter, at each fixed first coordinate the absolute sum over the second position is bounded by a row second norm times a column second norm, each bounded by the normalized inverse-square sum in four dimensions. Fixing a constant angular input instead amounts to summing its insertion with bounded entries. For the remainder use NA (5) and the inverse identity \(N=I-\Delta+\Delta N\Delta\). A single-coordinate mark is a bounded finite sum of rank-one factors \(P e_i e_j^*K\) times local smooth coefficients. Its quadratic inverse remainder pairs the row \(e_j^*K\Delta\) with the column \(\Delta P e_i\) through the bounded inverse. Each costs \(O_L(s_*)\), also for the preselected constant-column kernels. Lower terms use the same absolute cycle estimates after expanding the local coefficients to first order. This proves (A2) uniformly in the coordinate. The corresponding operator bound for \(j_a''(v)\) follows from the two-mark version of NA (5), including the two origin derivatives and the linear Taylor polynomial.

Consequently, in each fixed moment under the temporary mean hypothesis,
\[
          \|\nabla_y\mathcal U_2^+\|_{\rm op}\lesssim_L\lambda^2 .
                                                                    \tag{A3}
\]
Indeed the bare action Hessian has constant part D on H, linear v part removed by the cubic, and remaining operator norm \(O(|a|+\|v\|_\infty^2)\) by locality. The scaled log determinant contributes \(\lambda^2 j_a''\). We will estimate the **mean** of \(\mathcal U_2^+\) only after bounding the centered quantities.

The centered T output satisfies the same estimate as in NP §1, for all interpolations Y in (A1). For \(f=G e_i\) we have \(\|f\|_2\lesssim_L1\) by the inverse-fourth sum. The product Poincaré estimate applied to \(T_i(Y)\) costs the norm of \(A S_0^{(3)}[f](x+Y)\). Its centered part has bounded fixed moments up to logs by the rowwise linear estimates and \(\|A S_0^{(3)}[f]A\|_{\rm HS}\lesssim_L1\). The last bound follows by writing the local stencil with a shifted diagonal f and bounding the normalized convolution of two inverse squares by the inverse-fourth sum. The mean part is \(O_L(1)\) by \(\|A\|\lesssim R^{-1}\) and \(\|x+E Y\|_\infty\lesssim_L R\).

Apply that same centered estimate to \((G\mathcal U_2^+)_i\) using (A3). Its price is at most
\[
        C_p\|A\|\,\|G e_i\|_2\,
                  \big\|\|\nabla_y\mathcal U_2^+\|_{\rm op}\big\|_{L^p}
                   \lesssim_{L,p}\lambda^2/R .
\]
Thus \(\|B_i-E B_i\|_{L^p}\lesssim_{L,p}\lambda\). Since \(E B=-E y\) by the first high integration by parts, we already have \(\|B_i\|_{L^p}\lesssim_{L,p}R\) uniformly under the temporary hypothesis. This avoids estimating the uncentered \(G\mathcal U_2^+\) by its first norm at this stage.

Next use NP (5),
\[
        E yy^*-G=-E[(\nabla B)G]+E BB^* .
\]
In individual entries the first term costs \(O_L(\lambda R+\lambda^2)\) by (A3) and the two second-norm G columns against the expected leading local Hessian \(\lambda S_0^{(3)}[x+E y]\). The second term costs \(O_L(R^2)\). Hence all entries of \(E yy^*-G\) cost \(O_L(R^2)\). This need only be a bound at that order. In \(E T(Y)\) the pure Gaussian contraction is spatially constant and killed by G. The covariance error for Y is \(u^2(E yy^*-G)\), and the x and mean terms cost \(O_L(R^2)\) before G. The first norm \(O_L(R^{-2})\) of G now proves the last estimate in (A1).

For the remaining mean, one high integration by parts gives
\[
   E(y_i y_j y_k)=G_{ij}E y_k+G_{ik}E y_j-E(B_i y_j y_k)
                                  =O_L(R).
\]
The same entrywise bound holds for the threefold product of \(x+y\), by the temporary bounds and the fixed centered moments. Expand the action part of \(\mathcal U_2^+\) through its quartic price at zero. Constants vanish by \(P_H\). Its mean is the high projection of the sum of
\[
      (\partial_a S_a''(0)|_{a=0})[a](x+E y),\qquad
      \tfrac{\lambda^2}{6} E S_0^{(4)}[x+y,x+y,x+y,\cdot],
\]
up to a maximum error \(O_L(\lambda^3)\). Indeed the omitted local terms cost \(O_L(|a|^2+\lambda|a|+\lambda^3)\), using bounded moments and \(|a|\lesssim\lambda^2\). The projection costs logarithms. Both displayed terms cost \(O_L(\lambda^2 R)\). For the determinant use (A2) with the scaled factor \(-\lambda\), the rooted linear bound on \(x+E y\), and \(E s_*^2\lesssim_L\lambda^2\). It costs \(O_L(\lambda^2 R+\lambda^3)\) as well. This argument uses the actual fixed a, with the bounded array \(a/\lambda^2\) in the angular Hessian coefficient.

Finally
\[
 \|E y\|_\infty=\|E B\|_\infty
   \lesssim_L\lambda+\lambda^2/R+\lambda^3/R^2\lesssim_L\lambda
                   \ll R .
\]
At zero x the mean is zero by translation. Continuity gives the strict improvement along the whole segment. The centered bound for B then yields the remaining assertion of (A1). This is an actual-law estimate conditional on the deterministic chart inputs, separate from the formal proof of (1).

**GAP.** The estimates alone give no convergence or summability in increasing order and no bound on a physical thermal count.
