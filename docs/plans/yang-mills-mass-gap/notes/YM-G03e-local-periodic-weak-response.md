# YM-G03e. Localized weak Wilson face covariances on a fixed periodic four-torus

**Conjectured**, conditional on the fixed-box center localization and Gaussian chart of YM-R83d at `97f03981f2b9fd81517f2119c86ec4e8a0562db9`. **Reproduced** for all 576 position/orientation entries of the resulting rational formula on a $2^4$ torus. R83d already gives the joint limiting law of the six *total orientation energies*, including the complementary-plane covariance $-1/12$. Here the face positions are retained. The local critical correction cancels for scalar sums at any two distinct base vertices.

## 1. Statement

Fix a periodic rectangular four-dimensional lattice, all extents at least two, with $W$ sites. Write a positively oriented elementary face as $p=(v,a)$, $a=ij$, $i<j$, and set $X_p=\beta(1-\tau_p)$ in the isotropic Wilson probability measure. Let $P$ be the ordinary real periodic curl projection from all edge cochains to all faces, with zero symbol at zero momentum. Write $P_{pq}=P_{ab}(v-w)$, $q=(w,b)$. The local answer is
$$
 \lim_{\beta\to\infty}\operatorname{Cov}(X_p,X_q)
 =\tfrac32 P_{pq}^2+\mathbf 1_{a=b}P_{pq}/W+\kappa_{ab}/W^2,\qquad
 \kappa_{ab}=\begin{cases}
 5/12 & a=b,\\
 1/24 & |a\cap b|=1,\\
 -1/12 & a\cap b=\varnothing .
 \end{cases}
$$
In particular every complementary pair has limiting covariance $-1/(12W^2)$, independently of its displacement. Disjoint index sets give $P_{pq}=0$ in the curl symbol at every momentum. The sign is a fixed-volume physical energy effect. For the sum of all six face energies based at each vertex the formula instead reads
$$
 \lim_{\beta\to\infty}\sum_{a,b}\operatorname{Cov}(X_{v,a},X_{w,b})
 =\tfrac32\|P(v-w)\|_{\rm F}^2+\frac3W\mathbf 1_{v=w}.
$$
Each face is counted once in its positive orientation. Its single-face orbital function satisfies $O_p/\beta=-1+(2/3+1/\beta)X_p-X_p^2/(3\beta)$, so the orbital covariance in this scaling has $4/9$ times the displayed limit when interpreted as two local functions. The source-derivative identification uses distinct bases.

## 2. Local curvature vectors in the center chart

We use the **unmarked** stationary transverse integral in the sections “An anchored gauge chart and constant link logarithms” and “A fixed-box relative error bound” of YM-R83d. Marking individual faces directly would break the translation stationarity used to derive its orientation-wide generating function. Instead decompose the random curvature in the original isotropic ensemble.

Put $\delta=\beta^{-1/2}$. In the anchored slice links are $\exp[i(a_i+v_{x,i})\cdot\sigma]$, with $a_i$ constant and $v$ transverse of zero mean. Local traces are gauge invariant, so they can be evaluated on this representative. All center orbits give the same plaquette variables after multiplication by a flat center cocycle. Write $w=v/\delta$; the uniform transverse quadratic lower bound in R83d gives integrable Gaussian tails for $w$. Conditioned on the constant coordinates tending to zero, its normalized density tends in total variation to the fixed three-color transverse Gaussian of precision $d_1^*d_1$. Indeed the full action has zero first transverse derivative at $v=0$, and the quadratic form and smooth chart density tend to their values at zero; on bounded $w$ sets Taylor remainders vanish uniformly, and the uniform Gaussian tail handles the rest. This produces a limiting centered face field $G=d_1 w$, independent of the limiting constant variables, with covariance $P_{pq}I_3$.

For the constant part put $Y_i=\operatorname{Im}\exp(i a_i\cdot\sigma)$, $Y=r\Omega$ as a $3\times4$ real matrix, and $x=\delta/\sqrt{2W}$. R83d gives angular scale $\eta=x/r^2$ around the rank-one configurations $n s^T$, $n\in S^2$, $s\in S^3$, with the simultaneous sign identification. The logarithmic radial distribution permits simultaneous limits $r\to0$ and $\eta\to0$ with probability tending to one. For example keep $\sqrt x\log(1/x)\le r\le1/\log(1/x)$: the removed radii in the logarithmic region cost $O(\log\log(1/x))$ of its $\log(1/x)$ length; the subcritical ball and the complement of the chart are lower order by R83d. On the retained region its angular normal-coordinate estimate applies uniformly. The leading spherical measure is uniform in $n,s$. In the tangent-normal decomposition the two normal color rows perpendicular to $n$ are $\eta z_\alpha/\sqrt2$, $z_\alpha$ independent standard Gaussians on $s^\perp\subset\mathbb R^4$. This follows from the R83d expansion $f=|N|^2+O(|N|^3)$ and its integrable normal tail. The longitudinal directions are integrated over the rank-one manifold itself.

For an oriented face $a=ij$ define $b_a(s)=s_i e_j-s_j e_i$ and $Q_{ab}(s)=b_a(s)\cdot b_b(s)$. The logarithm of a constant plaquette is $\pm2Y_i\times Y_j+O(r|Y_i\times Y_j|)$, with a fixed common sign set by the quaternion convention. To obtain this relative error, write the group commutator minus identity as $(U_iU_j-U_jU_i)U_i^{-1}U_j^{-1}$; the difference is exactly the pure quaternion $\pm2Y_i\times Y_j$, and the remaining product differs from identity by $O(r)$. The conversion to the logarithm has the same relative accuracy in this chart. In the angular normal coordinates the linearized cross product is $r^2n\times(s_i N_j-s_j N_i)$, with remainder $O(r^2|N|^2)$. Since $2\sqrt\beta\,r^2\eta/\sqrt2=W^{-1/2}$, the limiting scaled constant face vectors $H_a$ are, conditionally on $n,s$, centered Gaussian with
$$
 \mathbb E(H_a H_b^T\mid n,s)=W^{-1}Q_{ab}(s)(I-nn^T).
$$
A common rotation in the two-dimensional transverse color plane, from the cross product with $n$, and the convention sign both cancel in this covariance.

The local logarithm with transverse field satisfies
$$
 \delta^{-1}\log U_p(a,\delta w)
 =\delta^{-1}\log U_p(a,0)+(d_1w)_p+O_B(r|w|+\delta |w|^2)
$$
in Lie-algebra vector coordinates, by smoothness of the four-link word. Its derivative at the origin is the signed lattice curl. The cutoff and Gaussian tails above show the remainder vanishes in probability. Consequently the joint limit of $X_p$ is $|G_p+H_a|^2/2$. Uniform integrability of all fixed products follows directly from the R83d common-mark ratio $I((1-c)\beta)/I(\beta)$, bounded at each fixed box for $0<c<1$, with $I$ the shifted unmarked partition. It is the moment generating function of $\sum X_p$ at $c$, and each $X_p$ is nonnegative.

## 3. Wick contraction and cancellations

At fixed $n,s$ the Gaussian cross-covariance matrix for the three-color fields at $p,q$ is $P_{pq}I+Q_{ab}(s)(I-nn^T)/W$. Wick's formula gives the conditional covariance of the two half-squared lengths as half the squared Frobenius norm of this matrix. Their conditional means are $3P_{pp}/2+Q_{aa}/W$ and $3P_{qq}/2+Q_{bb}/W$. The $S^3$ averages yield $\mathbb E Q_{ab}=\mathbf 1_{a=b}/2$ and
$$
 \mathbb E Q_{ab}^2+\operatorname{Cov}(Q_{aa},Q_{bb})=\kappa_{ab}.
$$
For identical orientations $Q_{aa}=s_i^2+s_j^2$ is uniform on $[0,1]$, giving $1/3+1/12$. For complementary orientations the scalar product is zero and the conditional means contain opposite fluctuations. For a shared index $Q_{ab}^2$ is the product of the other two squared components, of sphere mean $1/24$, and the two squared-length variables are uncorrelated. Total covariance now gives the stated local formula.

Finally $\sum_{a,b}\kappa_{ab}=3$. The trace of the projection symbol is three on every nonzero momentum and zero at the origin. Its Fourier coefficient therefore gives $\sum_aP_{aa}(v-w)=3(\mathbf1_{v=w}-1/W)$. This proves the distinct-vertex scalar cancellation. At fixed coupling and increasing period the derivation gives no uniform bound; the leading local limit is conditional on first taking weak coupling at a fixed torus. No tuned physical correlation length follows.

## Reproduction

Run `python3 periodic_local_faces.py` in the G03e evidence directory. On the $2^4$ torus the Fourier projection is rational. A separate degree-four sphere cubature integrates the conditional Gaussian raw second moment and the two conditional means, using all eight coordinate-axis points with total mass $1/3$ and all sixteen signed hypercube points with total mass $2/3$. The program compares all 576 distinct displacement/orientation entries, checks the complementary constant $-1/3072$, the scalar cancellation at every nonzero displacement and global scalar variance $141/2$ from the R83d gamma law.
