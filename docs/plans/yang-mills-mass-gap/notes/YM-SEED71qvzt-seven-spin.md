# YM-SEED71qvzt. Removing seven spins per twelve sites in the two-slice heat estimate

## Result

Take the fundamental SU(2) Wilson problem of SEED71qvzp on a spatial cube of side \(2m\), with \(12\mid m,\ N=(2m)^3,\ s=m/(2\beta)\). Use any of its smooth positive invariant trials v, its normalization ratio L, and either the full physical sector or its part even under a half translation. For \(0<\gamma<1/2\) choose the common right derivative coupling of §1 below.

One can integrate out \(7N/12\) SU(2) coordinates in addition to the usual simultaneous gauge reduction. The remaining scalar measure \(\mu\) is explicit. Its heat operator has ordinary X derivatives with coefficient \(1-2\gamma\) and R derivatives with coefficients \(\alpha_j\) given in (8). Write \(F(t)\) for its invariant heat trace **including one**. Put
\[
 g_*=c(1+\beta^2)^{-2}e^{-2\beta},\qquad
 \mathcal D=\left[1+C(1+\beta)^{21/2}
                  e^{-s\gamma g_*/236}\right]^{N/12}-1.
\]
For all sufficiently large \(\beta\), when \(s\gamma\ge236/(1+\beta)\), with absolute positive constants,
\[
 \boxed{\displaystyle
 S_m^{\mathcal G}\le L^m\left\{(1-e^{-2m\gamma})^{-12N}
        \left[F(s)+\mathcal D F\left(\frac{s}{C(1+\beta)}\right)\right]-1\right\}.} \tag{1}
\]
One can omit the shorter time by paying a smaller R coefficient everywhere as in §5. There is also a version using the original shorter Wilson thermal trace in §6. All three estimates use the same box and coupling.

The coefficient on R can stay a fixed multiple of \(\gamma\) on cells with small electric cost. For every fixed \(p<15/7,\ p>0\), its loss has the joint ordinary bound
\[
             E_\mu\prod_{j\in I}(\gamma/\alpha_j)^p\le C_p^{|I|}
                     \qquad(I\text{ any set of cells}).             \tag{2}
\]
This holds for every trial above. The **thermal diagonal** can still bias these weights.

At \(\log m/\beta\to3\pi^2/11\) and \(\gamma\) fixed or polynomially small in \(\beta\), \(\mathcal D\le\exp[-m^{1/4}]\) eventually. In particular, a sufficient pair of remaining conditions is
\[
        \limsup F(s)\le 1.0164,\qquad
        \log F\big(s/(C(1+\beta))\big)=o(m^{1/4}) .                \tag{3}
\]
Use the even sector and \(L^m=1+o(1)\) here. SEED71qvzp (1)–(2) and SEED71qvzo then apply. Neither heat estimate in (3) is established here.

## Labels

**Conjectured** for these estimates pending independent review. **Source-claims** for the transfer, the cited thermal implication and the issued running law. A parallel derivation supplied the coloring, angular comparison and conditional estimates. Independent paper readers checked the gauge coordinates, both conditional gap arguments, the orthogonal split and the cutoff. The disk computation below retains the radial factor in the derivative of the angular parameter. This is a paper calculation.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED71qvzp-pair-heat SEED71qvzo-mixed-transverse-entropy R428c-wilson-jumps SEED41e-odds SEED41c-holonomy R549-native-coarse-reduction
do
    git show ba7e267f2:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. Seven independent gauge coordinates per cell

Color a site by \(x_1+3x_2+5x_3\bmod12\). Call the odd sites black, the even sites white and the zero sites targets. Orient each spatial bond from black to white, inverting the two quaternions when needed. This is a fixed ambient orthogonal transformation. Each black site touches exactly one target, since \(\pm1,\pm3,\pm5\) exhaust the odd residues. The six black stars about each target form a cell of 36 links. There are \(N/12\) cells. The half translation preserves them as a collection.

Write the oriented pair as X and Y. At each link use
\[
       p=XY^{-1},\qquad Y=p^{-1}X .
\]
Take the cross matrix \(J=(1-2\gamma)\operatorname{Ad}_p\) in SEED71qvzp §5. This pairs derivatives along common right increments. In the left derivative arrays write \(a\) for the X derivative holding p fixed, and b for the p derivative holding X fixed. The original two arrays are \(a+b,-\operatorname{Ad}_p^{-1}b\). The energy at this link is
\[
        |a|^2+4\gamma a\cdot b+4\gamma|b|^2
           \ge (1-2\gamma)|a|^2+2\gamma|b|^2 .
\]
The new cross matrix is equivariant under the original joint action, in the oriented coordinates. Use this bound before any quotient.

On each black star v number its target link 0. Fix \(X_{v0}=1\) by simultaneous gauge at v. For invariant functions, the Haar quotient removes exactly these \(N/2\) X pivots. Drop their X derivatives, keeping all p derivatives. The other X derivatives and all p derivatives keep the same squared norms, since the fixing rotation depends just on the X pivots. The remaining gauge group acts at white sites. At each black site take the same rotation as at its target.

On each black star put \(h_v=p_{v0}\), \(Q_{vi}=p_{vi}h_v^{-1}\) for the other five. In each cell write \(Q_{vi}=R_{vi}w\) at the thirty nonpivots using one fixed directional anchor with \(R=1\). All changes preserve product Haar. The remaining gauge action on \(h,w,R\) is conjugation at the target. The same directional convention in each cell intertwines the translation.

In the pair density write \(b_0=av\) for the magnetic half weight times the trial, following SEED71qvzp. X uses just its nonpivots and the identity pivots. The other endpoint has
\[
         Y_{v0}=h_v^{-1},\qquad Y_{vi}=h_v^{-1}w^{-1}R_{vi}^{-1}X_{vi}.
\]
At Y alone use the black rotations \(wh_v\) and the target rotation w. The pivots become one and the nonpivots become \(R_{vi}^{-1}X_{vi}\), since none ends at any target. Denote that array by \(Y_0\). Thus \(b_0(Y)=b_0(Y_0)\). The electric weight leaves exactly the probability
\[
 d\mu(z)\prod_j d\nu_{j,z},\quad z=(X,R),\qquad
 d\mu\propto b_0(X)b_0(Y_0)\prod_j Z_j(R)\,dz ,
 \quad
 d\nu_{j,z}=Z_j(R)^{-1}\exp\!\left\{\beta\sum_{v\in j}
           \operatorname{Re}[(1+A_vw)h_v]\right\}dw\prod_{v\in j}dh_v,
 \quad A_v=\sum_{i=1}^5 R_{vi}.                                \tag{4}
\]
Here \(Z_j\) normalizes its displayed conditional law, including the anchor convention, and the reference measures are Haar. The seven variables within each cell interact. Distinct cells are independent **given z**.

In a pivot change with k other variables their gradients rotate isometrically. The new pivot derivative is the old one plus k rotated other derivatives. Cauchy gives the lower energy bound of half the nonpivot energy and \(1/(1+2k)\) of the new pivot energy. Use \(k=5,29\) successively. With \(V_j\) the nonnegative operator for the seven round gradients under \(\nu_{j,z}\), the resulting form dominates
\[
       (1-2\gamma)\mathcal E_X +\tfrac{\gamma}{2}\mathcal E_R+
                            \tfrac{\gamma}{59}\sum_j V_j .         \tag{5}
\]
Here and below we also use operator symbols for quadratic forms. The base has \(5N/2+29N/12=59N/12\) quaternion coordinates before the \(N/2\) remaining white gauges. The generic gauge quotient has \(53N/12\) units of three real dimensions, down from \(5N\). To check generic dimension, contract the black pivots in the X array. The remaining connected multigraph has at least two independent chords. At a common root their two based loops have nonparallel imaginary parts almost surely by Haar equivalence, leaving finite stabilizer.

### 2. A uniform seven-spin gap

Work on one cell, dropping j. Define
\[
 D_0=36-\max_{|w|=1}\sum_v |1+A_v w|,\qquad
 \Gamma=\min(\beta,\operatorname{gap}V).
\]
We will show
\[
 \Gamma\ge
 \begin{cases}
    c\beta,&D_0<1,\\
    c(1+\beta^2)^{-2}\exp[-\beta\min(2,7D_0/15)],& D_0\ge1 .
 \end{cases}                                                       \tag{6}
\]
All estimates are uniform in the retained pins. We give some detail because a bound by the full density ratio on the cell loses too much at physical coupling.

**Disk estimate.** Use coordinates \(q\in\mathbb R^2,\ |q|<1,\ l=1-|q|^2\) and the angle of the remaining two coordinates on \(S^3\). Haar is the product of uniform disk and uniform angle. The inverse round metric has blocks \(I-qq^T,1/l\). Any smooth positive log-concave probability density p on the closed disk satisfies
\[
     \operatorname{Var}_p f\le576\int l\,\nabla f^T(I-qq^T)\nabla f\,p\,dq.
\]
Indeed integrate independent \(x,y\sim p\) along \(q=(1-t)x+ty\) up to \(t=1/2\), then reverse. With \(M=\max p\),
\(p(x)p(y)\le p(q)\sqrt{M p(y)}\).
Also \(\int\sqrt{M p(y)}\,dy\le4\) by integrating the density at the midpoints from its maximizer to y. At fixed q,y let T be the largest \(t\le1/2\) keeping \(x=q+t(q-y)/(1-t)\) in the disk. Write \(A=q\cdot(q-y)/l,\ B=|q-y|^2/l,\ \lambda_0=T/(1-T)\).
 The two disk constraints give
\[
       B\le\min(1+2A,\lambda_0^{-2}-2A/\lambda_0),
       \qquad\sqrt{B+A^2}\le1/(2T).
\]
For the latter use \(-1/2\le A\le1/(2\lambda_0)\) and maximize the smaller of \(1+A,1/\lambda_0-A\). The speed in the dual weighted metric is \(\sqrt{B+A^2}/(1-t)\). Including the Jacobian, its integral at fixed q,y is at most
\((2T)^{-1}\int_0^T(1-t)^{-3}dt\le3/2\). The resulting two halves give the \(L^1\) gradient inequality with constant 12 for absolute deviation about a median. Apply it to the two squared parts about a median and use Cauchy to prove the stated bound. The segment argument on the open disk uses only interior derivatives and finite energy.

For the angle law proportional to \(e^{k\cos\theta}\) with \(k\ge0\), anchoring at zero gives a uniform Poincaré constant. On either semicircle integrate the derivative from zero and use Cauchy and the decreasing density with distance from zero. The constant \(\pi^2\) suffices. In particular a single spherical tilt \(e^{u\cdot h}\) on \(S^3\) has uniform gap by projecting to a disk containing the field, then averaging the independent perpendicular angle. The linear tilt is log-concave in that disk.

**Chord bound.** Integrating out h gives a white marginal proportional to \(\prod_v H(\beta|1+A_v w|)\), where \(H(t)=\int_{S^3} e^{t\operatorname{Re}h}dh\). The functions \(\log H(\sqrt x)\) and \(\log I_0(\sqrt x)\) for the corresponding circle average are increasing and concave for \(x\ge0\). Indeed the series coefficients of the derivatives divided by the original series coefficients are \(1/[4(k+2)],1/[4(k+1)]\), respectively, by the spherical even moments. The logarithmic derivative is the weighted mean of this decreasing sequence under weights proportional to the terms of the original positive series. It decreases by the covariance sign.

Set \(t_v=|A_v|,\ n_v=\bar A_v/t_v\) with arbitrary direction at zero. The v term of the white log weight is
\(\ell_v(u)=\log H(\beta\sqrt{1+t_v^2+2t_vu})\) at \(u=n_v\cdot w\). It is concave. Its excess over its chord on \([-1,1]\) is between zero and
\[
     \beta c(t_v),\qquad
     c(t)=\tfrac12\min(t^2,1/t)\le .1+(5-t)/10
                  \quad (0<t\le5),\qquad c(0)=0 .
\]
Indeed \(\log H\) is convex in radius with slope at most one. Subtract the chord of the radius, \(\max(1,t)+\min(1,t)u\), and maximize the difference directly. Keep exactly two factors with the largest c and replace the other four log factors by their chords. The oscillation of the total change is at most
\[
       \beta\min(2,.4+D_0/15)
\]
because \(\sum_v(5-t_v)\le D_0\) and the four smallest sum to at most two thirds of the total. When \(D_0\ge1\), \(.4+D_0/15\le7D_0/15\).

Project the reference white law onto a disk containing the two retained directions, adding a direction in case of degeneracy. The remaining linear field has magnitude at most \(4\beta\). If its perpendicular part has magnitude b, integration of the angle contributes \(I_0(b\sqrt l)\). The disk log density is concave by the preceding series calculation. The conditional angle has parameter \(k=b\sqrt l\). Differentiating the angular mean of f gives the mean derivative and the covariance with \(\cos\theta\) times \(\nabla k\). Since
\(l\nabla k^T(I-qq^T)\nabla k=b^2 l|q|^2\le b^2\), the disk and circle estimates and conditional variance give Poincaré constant \(C(1+\beta^2)\) for this reference. Returning to the exact white marginal multiplies the constant by at most the exponential of the oscillation just computed, by the minimum-over-constants formula for variance.

Given w, the h variables are independent single spherical tilts with uniform gap. Their conditional score under w differentiation has norm at most \(C\beta\). Differentiate the h-mean of f as above. The derivative error squared is bounded by \(C\beta^2\) times the conditional variance, which is controlled by the h energy. Combining the two variance bounds proves the second case of (6).

### 3. Strong relaxation on low-cost cells

For \(D_0<1\), every \(t_v>4\). Let \(w_*\) be a maximizing w. Rationalize the differences \(1+t_v-|1+A_vw_*|\) to obtain
\(\sum_v(1-n_v\cdot w_*)\le(5/4)D_0\).
Thus \(V=\sum n_v\) has length at least \(19/4\). Put \(u=V/|V|\). With \(r^2=1+t_v^2+2t_v x,\ r>3\), differentiation gives
\[
      3/4\le\ell'_v(x)/\beta\le4/3,\qquad
                -16/27\le\ell''_v(x)/\beta\le0 .
\]
Indeed \((\log H)'(\beta r)\to1\) uniformly here by direct comparison of two caps, and \((\log H)''\ge0\). Use \(t_v/r\in[4/5,4/3]\) and \(t_v^2/r^3\le16/27\) for the lower bounds.

Write \(G(w)=\sum_v\ell_v(n_v\cdot w)\), with ambient gradient g. Then
\[
 u\cdot g\ge(3/4)(19/4)\beta-(7/12)(5/4)\beta=17\beta/6,\qquad
 |\Pi_{u^\perp}g|\le(7/24)\sqrt{15}\,\beta <1.2\beta .
\]
Subtract the midpoint of the slope interval in the perpendicular component and use
\(\sum|n_v-u|^2=2(6-|V|)\). On the cap \(u\cdot w\ge.6\) we have \(w\cdot g\ge.74\beta\). Concavity in ambient coordinates therefore gives \(\nabla_S^2 G\le-.7\beta I\).

The Neumann gap on this convex cap is at least \(.7\beta\). For example, the integrated differentiated eigenfunction equation for \(-\Delta_S-\nabla_S G\cdot\nabla_S\) bounds its squared norm below by the integral of \((\mathrm{Ric}-\nabla_S^2G)(\nabla_S f,\nabla_S f)\). The other terms are the squared Hessian and the boundary second fundamental form on tangential gradients, both nonnegative.

On \(u\cdot w\le.7\) either \(|\Pi_{w^\perp}g|\ge.5\beta\) or \(w\cdot g\le-2.7\beta\). Indeed the first failure makes w within .18 of one of \(\pm g/|g|\), while \(u\cdot g/|g|>.92\). In the ground transform, multiplication by \(e^{G/2}\) gives potential
\[
        \tfrac14|\Pi_{w^\perp}g|^2+\tfrac12\Delta_S G,\qquad
        \Delta_S G=\sum_v\ell''_v|\Pi_{w^\perp}n_v|^2-3w\cdot g .
\]
The potential is at least \(c\beta\) on this latter region, by the bounds just proved. Subtract the mean on the first cap and apply the potential bound to the resulting f times a smooth cutoff equal to one through .6 and zero from .7. The cutoff derivative costs a constant times the squared norm on the first cap, already bounded by its Neumann inequality. This proves a white gap \(c\beta\).

The same cap and potential argument for \(G(h)=b\cdot h,\ |b|\ge3\beta\) gives a uniform gap \(c\beta\) for each conditional h. The covariance matrix of the joint w score at fixed w is bounded by \(C\beta I\), by applying this gap to the score components, whose h derivatives are bounded by \(C\beta\). Hence the derivative of the conditional h-mean differs from the mean derivative by a quantity of squared size at most \(C\beta\operatorname{Var}(f\mid w)\), controlled by a constant times the conditional h energy. Conditional variance proves the first case of (6).

**Ordinary joint price.** The measured sum of the 36 electric costs \(1-\operatorname{Re}p_e\) on the cell is at least \(D_0\). For any \(0<a<1\) and any set I of cells this gives
\[
              E_\mu\exp\left(a\beta\sum_{j\in I}D_{0,j}\right)
                           \le (1-a)^{-54|I|}.                      \tag{7}
\]
Indeed replace the normalized electric convolutions for those links by their versions at \((1-a)\beta\). The tensor product decreases in positive operator order, by the spherical multipliers in R428c K3a §1. Test against the **same** \(b_0\) on both ends in (4). Undoing one normalization costs at most \((1-a)^{-3/2}\), by substituting \(y=(1-a)x\) in the price integral with Haar weight proportional to \(\sqrt{x(2-x)}\,dx\) on \([0,2]\). Thus (7) needs no independence in the marginal, reflection argument at a pinned trial, or comparison between trial and exact vacuum.

### 4. Horizontal derivatives of the conditional mean and its complement

At each base z, let P be the orthogonal projection onto the single fiber constant, \(Q=1-P\), and \(P_j\) conditional averaging in j alone. Define
\[
 \kappa_j=\beta^2\min(\Gamma_j^{-1},\Gamma_j^{-2}),\qquad
 \alpha_j=\frac{\gamma}{C_0(1+\kappa_j)},\qquad
 {\cal A}(u)=(1-2\gamma)\int|\partial_X u|^2d\mu+
                    \sum_j\int\alpha_j|\partial_{R_j}u|^2d\mu.       \tag{8}
\]
Here \(C_0\) is a sufficiently large absolute constant, and \(F(t)\) in (1) uses \({\cal A}\) on scalar invariant functions. For fixed box and coupling the weights are positive and continuous by the minimum formula for the gap and uniform comparison of nearby conditional densities. They are invariant under the remaining gauges and permute with the cells under the translation. By (6), \(1+\kappa_j\le C\) on \(D_{0,j}<1\). Else it is bounded by a polynomial in \(\beta\) times \(\exp(7\beta D_{0,j}/15)\). This uses the first power of the inverse gap for the small gaps. For \(p<15/7\) choose \(7p/15<a<1\) and use \(D_{0,j}\ge1\) on the second set to absorb the polynomial into the slack. This proves (2) by (7).

For an R derivative i in cell j, set \(S_i=\partial_i\log \nu_{j,z}\) for its Haar density and \(B_i=S_i/2\) acting by multiplication. A metric connection, meaning a derivative satisfying the product rule for the changing fiber inner product, is
\[
              {\cal D}_i=\partial_i+B_i+P_j B_i-B_i P_j .
\]
Indeed the last two terms are skew adjoint and the derivative of the density has multiplier \(2B_i\). Also \({\cal D}_i1=0\), so P and Q are preserved. Take the plain derivative on X. All these definitions are equivariant. For fixed z write \(v_j(f)=\langle f,V_j f\rangle\) in the whole conditional product.

Since the score is centered in j, the error between \(\partial_i Pf\) and \(P\partial_i f\) is \(P[S_i(1-P_j)f]\). The conditional second moment of \(S_i\) is bounded by \(C\beta^2\min(1,\Gamma_j^{-1})\) by (4), using the sup bound and applying the gap to its seven-spin gradient. Also \(\|(1-P_j)f\|^2\le v_j(f)/\Gamma_j\). In the complement,
\[
       ({\cal D}_i-\partial_i)f=(1+P_j)B_i(1-P_j)f
\]
has squared norm at most \(C\beta^2 v_j(f)/\Gamma_j\). Consequently
\[
 \begin{split}
   |\partial_{R_j} Pf|^2
       &\le2\|P\partial_{R_j} f\|^2+C\kappa_j v_j(f),\\
   \|{\cal D}_{R_j} Qf\|^2
       &\le2\|Q\partial_{R_j}f\|^2+
                      C(1+\beta)\kappa_j v_j(f)
 \end{split}
\]
by \(\Gamma_j\le\beta\). The sums have only 87 real derivatives per j.

Taking \(C_0\) large in (8) leaves at least \(\gamma/118\) of the vertical energy in (5). Thus (5) dominates the direct sum
\[
             {\cal A}\quad\oplus\quad
       \left[\frac{{\cal A}^{\cal D}}{1+\beta}
                         +\frac{\gamma}{118}\sum_j V_j\right]_{Q}.  \tag{9}
\]
The horizontal connection form uses the same coefficients and the fiber squared norm. All terms are restricted to simultaneous invariants. The vertical form annihilates P. This argument compares quadratic forms before taking the trace. Replacing each \(\kappa_j\) by \(\beta^2/\Gamma_j\) in (8) allows deleting \(1+\beta\) in (9), at the cost of weakening also the principal coefficients.

**Why separate Q?** A uniform connection bound by a constant times the vertical form on low-cost cells would fail. Use two nonanchor entries \(R=\exp(\pm\delta\mathbf k)\) at each of the six black vertices, all others identity, with a small positive fixed angle. Then \(A_v=A=3+2\cos\delta,\ D_0=6(5-A)\). At the two configurations
\[
          w=\mathbf k,\qquad h_v=\epsilon_v(1-A\mathbf k)/\sqrt{1+A^2}
\]
with three plus and three minus signs, and their simultaneous reversal in h, the vertical gradient vanishes. The h assertions are single-field extrema and the w derivatives cancel. Differentiate one unchanged nonanchor R in direction \(\mathbf k\). The unnormalized log slopes have opposite values \(\pm\beta/\sqrt{1+A^2}\), so at least one normalized slope has magnitude at least \(\beta/\sqrt{26}\).

Use a smooth radial bump at that configuration of radius \(\beta^{-1/2}\), normalized in the fiber \(L^2\). Its vertical energy is \(O(\beta)\) by the zero gradient and \(O(\beta)\) Hessian bound on the log density. Its support has exponentially small mass by comparison with a fixed neighborhood of \(w=h_v=1\). Subtract its mean. The integral of the score against its square still has magnitude at least \(c\beta\), by the derivative bounds on \(S_i\). The bump respects the conjugation stabilizer of these pins. For **every** metric connection \(\partial_i+B'_i\) acting on such functions,
\(2\operatorname{Re}\langle f,B'_i f\rangle=E[S_i |f|^2]\).
Hence the squared correction norm divided by vertical energy can be at least \(c\beta\), even with \(D_0\) arbitrarily small.

### 5. Trace domination and the conditional product

Here are details for the potentially infinite-dimensional horizontal and vertical operators in (9). Identify the varying fiber with the fixed product Haar space by multiplication by the square root of its conditional density. In this frame the connection is the ordinary derivative plus smooth bounded skew adjoint terms at each fixed cutoff. P and Q become parallel subbundles. Smooth positive horizontal coefficients may be used first. Uniform relative approximation of the positive continuous coefficients by smooth invariant ones follows by smoothing and group averaging. The min–max principle passes two-sided relative form comparisons to the limit, including the traces by domination at a slightly smaller positive time.

On the full Q space let \(A'={\cal A}^{\cal D}/(1+\beta)\), \(V'=\gamma\sum V_j/118\). The connection heat satisfies the pointwise norm bound
\[
       |e^{-sA'/2}f|(z)\le
                           e^{-s{\cal A}/(2(1+\beta))}|f|(z).
\]
For a direct weak proof, for \(u=(I+tA')^{-1} f\) test by
\(\varphi u/\sqrt{|u|^2+\epsilon^2}\) with nonnegative smooth scalar \(\varphi\). The product rule and Cauchy make the term with differentiated unit vector nonnegative. The term with differentiated \(\varphi\) is the scalar form against the regularized norm divided by \(1+\beta\). Letting \(\epsilon\downarrow0\) gives the scalar resolvent subsolution. Compare by the positive part and take powers to obtain the heat bound.

Let \(P_{\rm inv}\) be the joint gauge and optional translation projection. The operator \(P_{\rm inv}e^{-sA'/2}\) has a kernel from one Q fiber to another with operator norm bounded by the nonnegative scalar invariant kernel at \(s/(2(1+\beta))\). Indeed averaging the norm comparison over the group first gives this scalar domination, since the group acts unitarily between fibers. To obtain a kernel, take matrix elements on a countable dense set of fixed vectors in the ambient fixed fiber, extending by zero on P. The scalar bound for simple functions gives absolutely continuous kernel measures on rectangles with densities bounded by the majorant times the two vector norms. Use partitions into disjoint rectangles to extend the bound to simple kernels, then take the common full-measure set for rational linear combinations. This gives the claimed operator bound by density.

Consequently, writing \(\tau=s\gamma/118\),
\[
 \begin{split}
 \operatorname{Tr}_{\rm inv,Q}e^{-s(A'+V')}
 &\le\|P_{\rm inv}e^{-sA'/2}e^{-sV'/2}\|_{\rm HS}^2\\
 &\le F\big(s/(1+\beta)\big)\,
          \sup_z\left[\prod_j\operatorname{Tr} e^{-\tau V_j(z)}-1\right].
 \end{split}                                                       \tag{10}
\]
The second line integrates the squared scalar kernel after taking the fiber Hilbert–Schmidt norm on the right. The subtraction removes just the product constant. It does not require independent gauge invariance of the factors.

For the first inequality work on the joint invariant Q space. Put \(U=sA',\ V=sV'\) here. To verify the trace inequality for form sums, the strip family \(C(z)=e^{-zU/2}e^{-zV/2}\) has operator norm at most one on the left boundary and Hilbert–Schmidt norm \(\|C(1)\|_2\) on the right. Thus
\(\|C(1/n)\|_{2n}^{2n}\le\|C(1)\|_2^2\). For instance apply three lines to sums of matrix elements on two orthonormal lists with coefficients \(d_i^{1-z/2}\) for positive \(d_i\) summing to one, then use finite-dimensional Schatten duality and exhaust finite compressions. For any unit vector u in both form domains,
\(\|C(1/n)u\|^2=1-(\mathcal E_U(u)+\mathcal E_V(u))/n+o(1/n)\).
Indeed \(\|(e^{-V/(2n)}-1)u\|=o(n^{-1/2})\) by dominated convergence, so insertion of this factor changes the \(1-e^{-U/n}\) loss by \(o(1/n)\).
 Jensen on the diagonal of \((C(1/n)^* C(1/n))^n\), in any finite list of form-sum eigenvectors, proves the assertion by taking limits. At fixed cutoff the sum has compact resolvent by control of all first derivatives up to a bounded zeroth-order error.

Each seven-spin law has log density with Laplacian bounded by \(C\beta\) in absolute value by (4). Its ground transform has potential at least \(-C\beta\). The one-sphere eigenvalues \(k(k+2)\) with multiplicity \((k+1)^2\) thus give
\(\operatorname{Tr}e^{-V_j/(1+\beta)}\le C(1+\beta)^{21/2}\).
For \(\tau\ge2/(1+\beta)\), spend at least \(\tau/2\) on the gap (6) for every excited eigenvalue. This gives the factor \(\mathcal D\) in (1) for the entire supremum in (10). Combine (9)–(10) by min–max and use the lift in SEED71qvzp to prove (1), with \(C=1\) in the shorter time denominator. With the weaker principal coefficients specified after (9), the same argument instead uses the same time s twice.

### 6. A cutoff paid by the shorter Wilson trace

There is a way to dispense with the entire centered-sector heat comparison if a short Wilson thermal budget is available. Put
\(A=s\gamma g_*/236\) and suppose \(m\log L\le A\). Then
\[
           S_m^{\mathcal G}\le
                    L^m[F(s)-1]+ e^{-A/2} S_{m/2}^{\mathcal G}.     \tag{11}
\]
All these traces are for the same spatial box. In (9) one only needs the vertical lower bound \(\gamma g_*/118\) on Q. On oscillator degree at least one the additional energy after multiplying by s is at least \(2m\gamma\). Both lower bounds after time scaling are at least \(2A\).

For clarity, the ordered initial sums of \(E_i=-m\log u_i\) dominate those of \(s\eta_i-m\log L\) in SEED71qvzp (5)–(7), where \(\eta_i\) are the joint invariant lifted energies. The assertion holds for the excited lists directly by first using those equations for \(\xi_i\), removing the common zero energy, and only then using \(u_i\le L\xi_i\). Hence one can sum the convex decreasing function \((e^{-x}-e^{-A})_+\) over the excited lists with the same inequality direction as the trace upper bound. For shifted energies of either sign use hinges \((z-x)_+\) integrated against
\(1_{z<A}e^{-z}dz+e^{-A}\delta_A(dz)\) on the whole real line. The right side receives contributions only from the scalar mean and Gaussian degree zero by the preceding comparison. For the missing mass use
\(\min(e^{-E_i},e^{-A})\le e^{-A/2} e^{-E_i/2}\).
This proves (11). The more general remainder \(e^{-(1-h/m)A}S_h^{\mathcal G}\) works for \(0<h<m\) by the same pointwise minimum bound. In particular \(\log(1+S_{m/2}^{\mathcal G})=o(m^{1/4})\) can take the place of the second condition in (3) on the stated running family.

### 7. Scale

Use the November pin in R549 §2.

~~~sh
g=c1bb5a5566b2bad9d593980d470439f815895317
git show "$g":lean/YM/Gauge/Colors.lean | sed -n '45,76p;150,185p'
git show "$g":lean/YM/Gauge/MatrixGroup.lean | sed -n '114,124p'
~~~

The fundamental SU(2) price is \(1-\operatorname{ReTr}(U)/2\). In the source's color inner product \(-\operatorname{ReTr}(AB)/2\) the imaginary unit quaternions are orthonormal. The six ordered nonzero basic brackets have squared length four. Thus the negative average trace of the squared adjoints is \(24/3=8\) and the slope is \(11/(3\pi^2)\). Under that running law, at fixed physical comparison size \(m=12\lfloor L_0/(12a_N)\rfloor,\ L_0>0\), one gets \(\log m/\beta\to3\pi^2/11\). The comparison boxes are chosen at the same coupling. There is no divisibility assertion about an arbitrary issued period. A one-sided upper bound on physical size alone does not force this ratio.

With \(\gamma\) at worst polynomially small, \(A=m^{1-22/(3\pi^2)+o(1)}\). The exponent exceeds \(1/4\), proving the claimed decay also after including the number of cells in \(\mathcal D\). The oscillator correction tends to one. More generally a strict lower bound above two on \(\log m/\beta\) permits a positive power in place of \(1/4\), chosen strictly below \(1-2/\liminf(\log m/\beta)\).

## Not done

**GAP.** The ordinary moment (2) does not control the diagonal of the evolving heat kernel. The base still has an extensive number of variables and both exact endpoint weights, including the vacuum. Smallness of the principal trace, and either the shorter-time budget or a direct estimate with the weaker coefficients, remain open. A thermal threshold would still have to hold at appropriate returns of the issued family with the original source and reconstruction hypotheses in order to draw a continuum conclusion.
