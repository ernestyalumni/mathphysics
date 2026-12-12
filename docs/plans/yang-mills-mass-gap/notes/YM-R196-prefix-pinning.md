# YM-R196 | Absolute opposite-slice information from partly pinned Wilson fields

## Result

Consider the actual four-dimensional periodic fundamental \(SU(2)\) Wilson law with one factor \(\exp[-t(1-\operatorname{ReTr}(U_p)/2)]\) per elementary face. Let the time period \(m\ge 8\) be even. Each spatial period is even and at least four. Their product is \(V\). Use \(X,Y\) for the complete spatial link configurations at times \(0,m/2\), respectively.

We give a sufficient criterion for **total** \(I(X;Y)\), in nats, using a Poincaré coefficient of the ordinary four-dimensional Wilson measure with selected individual links fixed near time zero. The number of fixed links grows. No assumption about the number of transfer modes is needed. The price of summing over the observed links is explicit.

* With spatial periods \(2m\) and \(t\sim a\log m\), \(a>0\), a coefficient \(C\le m^2/(400t(\log m)^2)\) on each required conditioning implies \(K_m=o(1)\). This conclusion allows \(t\sum_i p_i^{\rm bad}=o(1)\) as in Section 4. This input is open.
* At **fixed** \(0<t\le 7/20\) we obtain \(K_m<1/20\) for every even \(m\ge512\) with spatial periods \(2m\), using the residual-field bounds of YM-R190 and YM-R192. More generally the decay estimate holds at each fixed \(0<t<\sqrt{60/473}\), with a parameter-dependent rate.

Here \(Z_j\) denotes the partition function with time \(j\) and the same spatial periods and coupling, \(K_m=2\log Z_m-\log Z_{2m}\). The second conclusion improves the explicit width in YM-R192 by using a different passage from the field to the strip. It does not use Gaussian interpolation or a compact heat-trace estimate.

## Labels

**conjectured**. Analytic argument. We use the temporal one-form weight suggested in the parallel investigation YM-R193. The estimate in Section 2 has just one differentiated test and is proved below. The fixed-parameter application uses the matching, residual Hessian and weighted sphere estimates of YM-R190 and YM-R192. The transfer input in Section 1 is the positive Wilson transfer formula. No physical seed, simulation or formal replay.

## Evidence

### 1. Reducing to mutual information

Use product probability Haar, the unit round metric on \(SU(2)=S^3\), and the symmetric positive projected transfer \(T\) with the spatial price split into halves between steps. The opposite joint density against slice Haar is \(p(x,y)=T^{m/2}(x,y)^2/Z_m\), by conditioning at the two slices. The kernel of \(T^{m/2}\) is nonnegative. Thus the inner product of \(\sqrt{p^{\otimes2}}\) with its swap of second coordinates is \(Z_{2m}/Z_m^2\), by multiplying the four kernels around the doubled ring.

For completeness, view \(\sqrt p\) as a Hilbert–Schmidt kernel of squared norm one. The same inner product is the sum of fourth powers of its singular values. Its top singular value is at least the pairing against the product of square roots of the two marginal densities. The log of this pairing is at least \(-I(X;Y)/2\) by Jensen under \(p\). Consequently
\[
                              0\le K_m\le2I(X;Y).                   \tag{1}
\]
Only this simple transfer comparison will be used.

### 2. A covariance estimate with no derivative at the far end

Fix any subset of links at arbitrary values. On the product of the free links take the ordinary conditional measure \(\mu\) obtained by substituting the fixed values in the Wilson density. Assume
\[
                    {\rm Var}_\mu f\le C\int |df|^2\,d\mu,\qquad C>0.
\]
Assign a spatial link its integer time, and a temporal link the midpoint of its two times on the time circle. Let \(F\) be a smooth function with differential supported in link coordinates at times in \(A\), and \(G\) a bounded function of links at times at circular distance at least \(D>0\) from \(A\). Here support concerns **coordinate indices**. Put
\[
                \kappa=\operatorname{arcosh}(1+1/(3tC)).
\]
We claim
\[
 |{\rm Cov}_\mu(F,G)|\le
              \tfrac32\sqrt C\,e^{-\kappa D/2}
              \|dF\|_{L^2(\mu)}\sqrt{{\rm Var}_\mu G}.                \tag{2}
\]

Here is a weighted energy proof. Write \(\mu\propto e^{-W}\) times product Haar. Let \(d^*\) be the adjoint of exterior differentiation in this measure, \(L=d^*d\) on functions, \(\mathcal H=dd^*+d^*d\) on one-forms. Thus
\(\langle h,\mathcal H h\rangle=\|d^*h\|^2+\|dh\|^2\ge0\), also for a form which is not exact. For \(P_s=e^{-sL}\), \(a_s=dP_s F\) solves \(\partial_s a_s=-\mathcal H a_s\) by \(d^2=0\). The weighted Weitzenböck formula is
\[
       \mathcal H=\nabla^*\nabla+{\rm Ric}+\nabla^2W .
\]
Indeed the ordinary formula acquires \(d\iota_{\nabla W}+\iota_{\nabla W}d\) from the weighted adjoint. On a one-form this adds covariant differentiation along \(\nabla W\), absorbed in the weighted rough Laplacian, and the Hessian term. The product connection preserves each link summand of the cotangent bundle. Only the off-diagonal blocks of the last term can mix these summands. All arguments can first use smooth tests on this finite compact product with smooth positive weight.

Multiply each link component at time \(u\) by \(e^{w(u)}\), where \(w(u)=\kappa\min(D,\operatorname{dist}(u,A))\), writing \(M\) for this multiplier. It is independent of the field coordinates. In the symmetric part of \(M\mathcal H M^{-1}-\mathcal H\) the block at distinct links \(i,j\) is multiplied from the original Hessian by \(\cosh(w_i-w_j)-1\). Each mixed block of a single face has norm at most \(t\), since velocities on two different unit quaternion factors have the same norms after translations or inversion and the real part of a product is bounded by its norm. Summing absolute norms with multiplicity gives these row bounds:
\[
\begin{array}{ll}
 \text{spatial} &t[2(\cosh\kappa-1)+4(\cosh(\kappa/2)-1)],\\
 \text{temporal}&12t(\cosh(\kappa/2)-1).
\end{array}
\]
The two time plaquettes of a spatial link each have one spatial link at time distance one and two temporal links at half distance. A temporal link is in six such faces with two spatial links each. Same-time contributions vanish. Fixing coordinates only removes terms. Since \(\cosh(\kappa/2)-1\le(\cosh\kappa-1)/4\), both rows are bounded by \(b=3t(\cosh\kappa-1)=1/C\). Symmetry and \(2xy\le x^2+y^2\) give the same quadratic-form bound.

Write \(h_s=Ma_s\). The evolution implies
\[
 \tfrac12(\|h_s\|^2)'\le -\|d^*h_s\|^2+b\|h_s\|^2,
 \qquad
 \int_0^S e^{-2bs}\|d^* h_s\|^2ds\le\tfrac12\|dF\|^2 .                \tag{3}
\]
We used \(Ma_0=a_0\), and discarded the nonnegative energy \(\|dh_s\|^2\). For smooth \(G\), subtract its expectation. On the support of \(dG\) the weight is exactly \(e^{\kappa D}\). Hence the contribution from time zero through \(S\) to the covariance is bounded by
\[
 \left|\int_0^S\langle dP_s F,dG\rangle ds\right|
    = e^{-\kappa D}\left|\int_0^S\langle d^*h_s,G\rangle ds\right|
    \le \frac{e^{-\kappa D+bS}}{2\sqrt b}\|dF\|\|G\| .
\]
Cauchy with (3) gives the last step. The remainder is \({\rm Cov}_\mu(P_S F,G)\), bounded by \(e^{-S/C}\sqrt C\|dF\|\|G\|\) using the Poincaré inequality twice, first for relaxation and then for the initial variance. Set \(S=C\kappa D/2\). This proves (2), also for bounded measurable \(G\) by \(L^2\) approximation **in its own coordinates**. No bound on its gradient enters.

### 3. One link at a time

Take an ordered list \(R=(U_1,\ldots,U_N)\) of distinct links whose times are within distance \(w\) of zero, with \(D=m/2-w-1>0\). Require that \(X\) and \(Y\) be conditionally independent given \(R\). One universal choice is the list of all \(3V\) spatial links of \(X\) itself, \(w=0\). Section 5 gives a choice with \(w=1,\ N\le11V\) adapted to the matching.

For each index \(i\), substitute the values of the prefix \(U_1,\ldots,U_{i-1}\) in the Wilson law. Work under that conditional law and suppose first that it has coefficient at most \(C\). The other links, including \(U_i\), are still free. The one-link density of \(U_i=z\) relative to Haar, given all links except itself, is
\[
         F_z=\frac{\exp(t z\cdot w_i)}{j(t|w_i|)},\qquad
         w_i=\sum_{k=1}^6 p_k,\qquad
         j(r)=\int_{S^3}e^{r y_1}\,d\sigma(y).
\]
Here \(p_k\) are the adjacent three-link transports, oriented like \(U_i\). For clarity \(w_i\) is a quaternion, distinct from the width \(w\). View \(F_z\) as a function on the original free product, independent of the \(i\)-th coordinate. It satisfies
\[
     e^{-12t}\le F_z\le H_t,\qquad
     H_t=\sup_{0\le r\le6t} e^r/j(r)\le e^{6t}.
\]
In addition \(H_t=O((1+t)^{3/2})\). In polar coordinates at its maximum the tilt integral is \((2/\pi)\int_0^\pi e^{r\cos\theta}\sin^2\theta\,d\theta\). On \(0\le\theta\le (1+r)^{-1/2}\) the exponential is at least \(e^{r-1/2}\) and \(\sin\theta\ge\theta/2\). This proves the polynomial bound.

All coordinates in \(dF_z\) have time within \(w+1\) of zero. Each three-link route has distinct links and the six routes for this edge are disjoint as edge sets. Hence for a free tangent vector \(v\), \(|dw_i[v]|\le\sqrt{18}|v|\). Differentiating the normalizer subtracts a conditional mean of the spin. Thus
\[
   |dF_z|\le2t\sqrt{18} F_z,\qquad
   \int_{S^3}\|dF_z\|_{L^2(\mu)}\,d\sigma(z)
          \le2t\sqrt{18H_t}.                                         \tag{4}
\]
For the second inequality apply Cauchy in \(z\) and integrate \(F_z^2\le H_t F_z\), using \(\int F_z\,d\sigma(z)=1\) pointwise. This avoids paying the full pointwise maximum of the density.

Let \(p_Y(z)=\mathbb E[F_z\mid Y]\) and \(p(z)=\mathbb E[F_z]\) with the prefix still held fixed. These are precisely the conditional and ordinary densities of the next link under that prefix because \(Y\) excludes the link. With \(G_z(Y)=\operatorname{sign}(p_Y(z)-p(z))\),
\[
 \mathbb E|p_Y(z)-p(z)|={\rm Cov}(F_z,G_z(Y)).
\]
The variance of \(G_z\) is at most one. All versions can be chosen jointly measurable by using the finite positive density integrals. Integrate (2) and use (4) to get
\[
 \mathbb E\int |p_Y-p|\,d\sigma
                 \le3t\sqrt{18 C H_t}\, e^{-\kappa D/2}.             \tag{5}
\]
For the conditional mutual information at this prefix, adding the mean reverse divergence gives
\[
 \begin{split}
 I_\mu(U_i;Y)&\le\mathbb E\int (p_Y-p)\log(p_Y/p)\,d\sigma\\
             &=\mathbb E\int (p_Y-p)\log p_Y\,d\sigma
             \le12t\,\mathbb E\int|p_Y-p|\,d\sigma .
 \end{split}
\]
The log of \(p\) cancels **after averaging**. Every \(p_Y\) inherits the stated pointwise bounds. Even for a prefix with no useful Poincaré estimate, \(I_\mu(U_i;Y)\le\mathbb E\int p_Y\log p_Y\,d\sigma\le6t\) by comparison with Haar.

### 4. Sum over prefixes and the physical scale

Let \(p_i^{\rm bad}\) be the probability of a measurable exceptional set for the \(i\)-th prefix outside which the conditional Poincaré coefficient is at most \(C\). All these probabilities refer to the same ordinary Wilson law. One may use any measurable sufficient criterion, or test the bound on a countable form core. By conditional independence, the chain rule and (1),
\[
\begin{split}
 K_m\le 2I(X;Y)&\le 2I(R;Y)=2\sum_i I(U_i;Y\mid U_1,\ldots,U_{i-1})\\
      &\le 72 N t^2\sqrt{18 C H_t}\,e^{-\kappa D/2}
                              +12t\sum_i p_i^{\rm bad}.             \tag{6}
\end{split}
\]
No independence of the prefix events is needed. In particular, a bound on the fraction of bad prefixes alone would still incur a factor \(N\). In (2) the Poincaré estimate was needed only on the source test and its scalar heat evolution. It would suffice for every \(F_z\) of (4) to have
\(\sqrt{{\rm Var}_\mu(P_s F_z)}\le\sqrt C e^{-s/C}\|dF_z\|_2\)
at the chosen \(s=C\kappa D/2\). The short-time bound uses only the global nonnegative Hodge form on the free variables. This weaker condition still needs proof.

Now set \(V=(2m)^3\), \(N=O(V)\), \(w=O(1)\), \(t\sim a\log m\) with \(a>0\), and choose
\[
                        C=\frac{m^2}{400t(\log m)^2}.
\]
The coefficient multiplying the exponential in (6) is \(O(m^4(\log m)^{5/4})\), using the polynomial bound on \(H_t\). Since \(\operatorname{arcosh}(1+x)\sim\sqrt{2x}\) at zero from above,
\[
                   \frac{\kappa D}{2\log m}
                     \longrightarrow \sqrt{400/24}>4.
\]
Thus the first term tends to zero. The same conclusion holds with 400 replaced by any constant strictly greater than 384. If \(t\sum_i p_i^{\rm bad}=o(1)\), we get \(K_m=o(1)\). Even \(t\sum_i p_i^{\rm bad}\le 1/300\) gives \(K_m<1/20\) eventually. The corresponding statements on any frequent subsequence have the same fixed length multiplier when \(m=LM\). All estimates here concern the extensive cost.

### 5. Conditioning only the residual field

Use the matching of YM-R190 Section 3 before conditioning. For every elementary face exactly one link is selected. Denote selected spins by \(y\), the others by \(x\). List in \(R\) the residual spatial links at times \(-1,0,1\) and all residual temporal links of the two steps between them, in any fixed order. Thus \(w=1\) and \(N\le11V\). This is a thin collar variant of the one-slice test.

The residual part of \(X\) is now determined. Every selected spatial link of \(X\) has all six route arguments in \(R\). In the original product integral all factors involving any of these selected links therefore depend only on it and \(R\). The selected links of \(X\) are conditionally independent of the whole remaining field given \(R\), proving the required separation. The choice of the collar permits every prefix to be fixed **without pinning any selected link**.

For any such prefix, integrate all \(y\) as in YM-R190. The marginal log density of the remaining \(x\) is exactly the restriction of the original marginal log density to the specified values. The upper Hessian bound \(107t^2/5\) of YM-R190 (8) holds on every subproduct by extending velocities by zero. The single-link bounds in YM-R192 (7) are unchanged, since all six occurrences persist for every free link. YM-R192 Section 2 therefore gives a Poincaré coefficient
\[
              C_X=\frac1{3-(473/20)t^2}
                    \quad(0<t<\sqrt{60/473})                          \tag{7}
\]
by linearizing its logarithmic Sobolev inequality at the constant function. This application uses only local counts, valid with the periods here. Each direction has at least four sites, so a link and its inverse orientation on a different step do not coincide and the six staple paths share no edge at each selected link.

We give an elementary Poincaré estimate for \(y\) conditional on \(x\). On a single sphere the log tilt is \(r u\) with \(u\) the first coordinate, \(0\le r\le6t\). Conjugation to Haar by the square root of the density gives the nonnegative operator
\[
               -\Delta+\tfrac14 r^2(1-u^2)-\tfrac32 r u .
\]
For \(r\le 21/10\) its first positive eigenvalue is at least two. To see this, use the subspace orthogonal to **the Haar constant** in the min-max principle for the second eigenvalue. Write \(f=f_1+f_2\) in this subspace, with \(f_1\) linear and \(f_2\) orthogonal to all constants and linear functions. The spherical Laplacian costs are at least \(3\|f_1\|^2\) and \(8\|f_2\|^2\), respectively, by the standard eigenvalues \(j(j+2)\). The diagonal integral of \(u|f_1|^2\) vanishes by parity. The projection of \(u f_1\) on degrees at least two has norm at most \(\|f_1\|/2\). Indeed for \(f_1=2a\cdot y\), \(|a|=1\), its squared norm is
\[
        \frac{1+2a_1^2}{6}-\frac{a_1^2}{4}\le\frac14.
\]
Here \(\mathbb E y_i^2=1/4,\ \mathbb E y_i^4=1/8,\ \mathbb E y_i^2y_j^2=1/24\) for \(i\ne j\) under Haar. These follow by expanding the fourth moment of \((y_1+y_2)/\sqrt2\) and \((\sum y_i^2)^2=1\). Real functions suffice.

Set \(a_*=\|f_1\|,\ b_*=\|f_2\|\). Thus \(\big|\int u f^2\,d\sigma\big|\le a_*b_*+b_*^2\) by Cauchy. After dropping the nonnegative quadratic potential and subtracting \(2\|f\|^2\), the form is at least
\[
       a_*^2+\tfrac{57}{20} b_*^2-\tfrac{63}{20}a_* b_*\ge0
\]
since \(57/20>(63/40)^2\). The zero eigenspace is one dimensional by connectedness. The codimension-one comparison thus proves the claimed gap even though the true ground state after conjugation is not the constant. Tensorization gives conditional coefficient \(C_Y=1/2\) for \(t\le7/20\). For the rest of the fixed range use \(C_Y=(3-15t/2)^{-1}\) by YM-R192 (6).

It remains to return from the marginal to the free field. For a free test \(F\) and \(g(x)=\mathbb E_y F(x,y)\), differentiating the normalized conditional density gives
\[
              dg[v]=\mathbb E_y d_xF[v]+
                      {\rm Cov}_y\Big(F,t\sum_e y_e\cdot dw_e[v]\Big).
\]
Here \(w_e\) denotes the sum of staples at the selected link \(e\). The variance of the second argument is at most \(27t^2|v|^2\): the conditional spins are independent, their covariance operators have norm at most \(1/4\) by YM-R190 Section 3, and \(\sum_e |dw_e[v]|^2\le108|v|^2\) by counting six occurrences at each free residual link. Cauchy and the conditional variance inequality give
\[
             |dg|^2\le(1+27t^2 C_Y)\mathbb E_y |dF|^2 .
\]
Decomposing the variance at \(x\) proves for every prefix, at all fixed values, the common coefficient
\[
                       C=C_Y+C_X(1+27t^2 C_Y).                      \tag{8}
\]
It is finite throughout the stated fixed interval. At \(0<t\le7/20\) we have \(C_X\le8000/823\), \(C_Y=1/2\), hence \(C\le43283/1646<27\).

### 6. Explicit width

Take \(C=27\), \(0<t\le7/20\), \(V=(2m)^3\), \(m\ge512\) even. There is no exceptional term. Then
\[
 \kappa\ge13/50,\qquad
 \sqrt{H_t}\le e^{3t}<3,\qquad
 72\cdot11\cdot8\,(7/20)^2\sqrt{18\cdot27}\cdot3<2^{16}.
\]
For the first bound, \(\cosh(13/50)-1<7/200<1/(3\cdot(7/20)\cdot27)\), by summing the even series with a geometric majorant after the quadratic term. By (6),
\[
             K_m\le2^{16}m^3\exp[-(13/100)(m/2-2)] .
\]
At 512 the log of the upper bound is \(43\log2-33.02<-3\), using \(\log2<0.695\). It decreases thereafter, since \(3/m<13/200\). As \(e^3>20\), this proves \(K_m<1/20<\log(53/50)\). For general fixed \(0<t<\sqrt{60/473}\), (6) and (8) give exponential decay with the explicit prefactor \(O_t(V)\) on any of the spatial tori considered here.

## Not done / not checked

GAP: nothing here bounds (7) beyond its fixed interval or supplies the hypotheses of Section 4 at the physical coupling. A coefficient for just the unconditioned field need not be valid after each prefix is fixed. The proof avoids any conclusion from a single transfer eigenvalue about the whole trace. No continuum mass gap or uniqueness result follows.

## Resume here

Study the short-time relaxation of the particular functions \(F_z\) in Section 4 at a mesh-dependent time. The Poincaré hypothesis on arbitrary tests could be much stronger than this input. A new estimate must be averaged over the pinned links with the cost of exceptional values included.
