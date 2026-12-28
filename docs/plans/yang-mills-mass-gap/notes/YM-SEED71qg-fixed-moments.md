# YM-SEED71qg. Reflection of Wilson paths and fixed-order face moments

## Result

Use the ordinary periodic SU(2) Wilson law of SEED69, probability Haar with density proportional to \(e^{-\beta S}\), \(S=\sum_f(1-\operatorname{Re}U_f)\), in unit quaternions. Take
\[
 \delta=\beta^{-1/2},\quad L=\lfloor\beta^{1/12}\rfloor^2,\quad
 s\ge L,\quad T=\min(s,\lfloor\beta^{1/4}\rfloor),\quad
 n_*=\min(\lfloor s/1024\rfloor,\lfloor\beta^{1/4}\rfloor)
\]
on the \(4s,8s,8s,8s\) torus. For each **fixed** \(2\le p<\infty\) and sufficiently large coupling I obtain, for every unit color i and every positive face within maximum distance \(n_*\) of the frame root,
\[
       \boxed{\displaystyle
       \|V_i^{n_*}(f)\|_p+\|V_i^L(f)\|_p\le C_p/T .}               \tag{1}
\]
These are the scaled face residuals with common-frame scores of SEED61 (2). Through maximum side \(t\le\lfloor n_*^{2/3}\rfloor\), the rectangular chord has p-norm at most \(C_p\delta\sqrt t\).

At the actual exterior \(E_d\) of SEED68b §1, \(d=\lfloor s/4\rfloor\), the root 12-plaquette cost \(c_f=1-\operatorname{Re}U_f\) satisfies
\[
 \boxed{\begin{split}
   \|E_d(c_f-E c_f)\|_p&\le C_p/(\beta T^2),\\
   0\le\operatorname{Cov}(c_f,c_{f+2s e_3})&\le C/(\beta^2 T^4).
 \end{split}}                                                     \tag{2}
\]
In particular the covariance is \(O(\beta^{-3})\) at \(s\ge\beta^{1/4}\). The proof gains moments by reflecting two paths sharing the same endpoints. It then alternates the small-rectangle estimate with the averaged-frame estimate. No independence between different unconditioned rectangles is required.

## Labels

**Conjectured** pending independent review. **Source-claims** for the parallel variations, point estimates, conditional squared face identity and original boundary geometry. The PI checked the conditional reflection and suggested keeping the entire short remainder in the rectangle subdivision. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED60-rotation SEED61-conditional-moments SEED68b-plaquette SEED69-common-frame SEED71qe-closed-pairing SEED71qf-point-perimeter
do
    git show 13faa15e8:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. An exact gain at a doubled side

For sides a,b in two distinct directions write \(D_p(a,b)=\|U_{\partial(a,b)}-1\|_p\). At a doubling with the midpoint and opposite site planes distinct and each half strictly inside the corresponding half-period,
\[
       D_p(2a,b)\le 2^{1-1/p}D_p(a,b).                            \tag{3}
\]
The same applies on interchanging axes. Indeed fix **all tangential links** on the two planes perpendicular to the doubled direction, one at the midpoint and the other halfway around the period. The fields on the two open sides including the respective normal bonds are independent given these pins, by factorization of the plaquettes. Site reflection interchanges the halves, preserves the action and Haar measure, and fixes the tangential pins individually.

Let C be the transport along the midpoint side of length b. Write \(P_+,P_-\) for the transports along the three other sides of the two half rectangles, both running from the tail of C to its head. They are conditionally independent with the same conditional law. The full chord is \(|P_+-P_-|\), and \(|P_\pm-C|\) are the half chords. On any probability space with law \(\pi\) the map
\[
       f\longmapsto f(x)-f(y),\qquad \pi(dx)\pi(dy)
\]
has norm at most \(\sqrt2\) at order two by centering, and at most 2 at infinity. Interpolation gives \(2^{1-1/p}\) on \(L^p\), also for Euclidean vectors. For clarity, one can use complex vector coordinates and the scalar three-lines argument. For unit-norm simple input f and dual test g at orders \(p,p'\), retain their unit directions and replace their lengths by
\(|f|^{p(1-z)/2}\), \(|g|^{p'(1+z)/2}\), keeping zeros at zero. The bilinear pairing of the difference with the dual test has boundary bounds \(\sqrt2,2\) on \(\operatorname{Re} z=0,1\). At \(z=1-2/p\) the lengths are the original ones. Approximation gives the asserted norm. Apply this to \(P-C\) conditionally and integrate the p-th powers. This proves (3) with the original measure on the pins.

### 2. A scale implication

It suffices to prove (1) at fixed even \(p\ge4\). For an integer n in \([\lfloor\sqrt{n_*}\rfloor,n_*]\) consider the assertion
\[
 {\cal P}(n):\quad \sup_{|x_f|\le n,\ i}\|V_i^n(f)\|_p\le K_p/n, \tag{4}
\]
uniform in roots and signed coordinate orders. Distances are maximum distances on the lift. Constants at each use may depend on the preceding constant and p. I will show that (4) implies \({\cal P}(n')\) whenever
\[
      n\le n'\le\min(n_*,n^{\gamma_p}),\qquad
                        \gamma_p=1+\frac{2}{3(p-2)} .             \tag{5}
\]
All estimates below use the same finite torus throughout this implication. In particular any box of side up to \(32n'\) and the paths used in the proof fit within the respective half periods.

Use the SEED61 cochains
\[
 v_f^n=\chi_f^n d_1^* A_4^{-1}\delta_f,\quad
 w_f^n=\chi_f^n d_2 A_4^{-1}\delta_f,\quad
 e_f^n=\delta_f-d_1v_f^n-d_2^*w_f^n .
\]
The plateau radius is \(\lfloor2^{-20}n\rfloor\) with support inside twice that radius. The scalar Laplacian on faces is \(A_4=d_1d_1^*+d_2^*d_2\) and \(\delta_f\) denotes a point mass. Define \(L_e=g_x U_e g_y^{-1}\), \(A'_e=\delta^{-1}\operatorname{Im}L_e\) and \(F(f)=\delta^{-1}\operatorname{Im}L_f\) in the signed coordinate paths from the common root. Thus \(V_i^n(f)=i\cdot F(f)-Z_{v_f^n,i}\) with \(Z_{a,i}=\delta^{-1}D_{a,i}S\), using the parallel left generator of SEED69 (5).

For any deterministic real cochain a in the lift, the moment identity and the real Hessian estimate give
\[
 \begin{split}
   \|Z_{a,i}\|_p^2
    &\le (p-1)\|D_{a,i}^2 S\|_{p/2}
       \le C_p\big(\|d_1a\|_{\ell^2}^2+\delta^2 H(a)\big),\\
 H(a)&=\sum_g (1+|x_g|)\left(\sum_{l\in g}|a(l)|\right)^2 .
 \end{split}                                                       \tag{6}
\]
Integrate the score against its \((p-1)\)-st power and use Hölder. In the real trace with parallel insertions the linear imaginary error at identity vanishes. The squared chord errors at g have norm \(O_p(\delta^2(1+|x_g|))\) at order \(p/2\) by SEED60 (1). This is the argument of SEED71qf (6) before taking the expectation of the Hessian.

### 3. Small perimeter and larger chords

Assume (4). First for \(t=\max(a,b)\le n^{2/3}\) one has
\[
                              D_p(a,b)\le C_p\delta\sqrt t .       \tag{7}
\]
Use the root at a corner. For the oriented face indicator h of the rectangle, take \(a_h=\sum_f h(f)v_f^n\). The residual sum has p-norm at most \(C_p t^2/n\) by (4). By SEED71qf §3,
\[
       \|d_1 a_h\|_{\ell^2}\le C(\sqrt t+t^2/n^2),\qquad
       H(a_h)\le C t^5 .
\]
The first inequality uses the Green inverse-square sum over the four boundary runs and the point curl tails. The second uses the inverse cubes with weights at center distance at most t. Thus (6) bounds the score by \(C_p(\sqrt t+t^2/n^2+\delta t^{5/2})\). Linearizing the faces to their boundary and multiplying just the boundary links adds at most \(C_p\delta t^3\) after scaling, exactly as in SEED71qf §3 using chord moments of order \(2p\). All these scaled terms are bounded by \(C_p\sqrt t\) since \(t^{3/2}\le n\le\beta^{1/4}\).

Take m the largest dyadic length at most \(n^{2/3}\) and \(\theta=1-1/p\). For \(m\le t\le 64 n'\) we have
\[
                    D_p(a,b)\le C_p\delta\sqrt m\,(t/m)^{2\theta}.  \tag{8}
\]
Partition each axis into its distinct dyadic pieces of length at least m and a **single** shorter remainder if needed. On pieces at least m, start from m and double, leaving any short side at its true length. By (7) and (3) each tile costs at most \(C_p\delta\sqrt m\) times the product over its large sides u of \((u/m)^\theta\). An axial cut factors the whole holonomy into transported subloops, so the norm on the whole is bounded by the sum over tiles. Along each axis the factors sum geometrically to at most \(C_p(t/m)^\theta\), including its possible single remainder. No reweighting of the law or seam is used.

### 4. Closed pairings through the next scale

On a box centered about the root of dyadic side b between \(8n'\) and \(16n'\), repeat the shifted dyadic construction in SEED71qe §2. The paths go from the common root through cell anchors to the final vertices, with a single random shift reduced modulo every side. Write \(Q_x\) for the average of their transports times \(g_x^{-1}\) and \(Y_{xy}=Q_x L_{xy}-Q_y\). We have \(|Q_x|\le1\). Define for dyadic u up to b
\[
         h(u)=\sqrt{u}+\sqrt m\,(u/m)^{2\theta}.
\]
By (7)–(8) the p-norm of each chord used in compressing a path at scale u is at most \(C_p\delta h(u)\), also allowing sides a fixed factor up to four times u. Each joining of two coordinate paths needs only boundedly many run swaps. Summing geometrically up to a scale u costs \(C_p\delta h(u)\) again.

For adjacent vertices, the largest side at which their paths separate equals u with probability at most \(1/u\) in the grid shift. Above that scale the paths share their anchor prefix. Compress the two remaining paths to the same coordinate order, including the adjacent edge on one. By Minkowski over the shift,
\[
 \|Y_{xy}\|_p\le C_p\delta\sum_{u\le b\ {\rm dyadic}}h(u)/u
 \le C_p'\delta\left(1+\frac{(n')^{1-2/p}}{m^{3/2-2/p}}\right)
 \le C_p''\delta.                                                  \tag{9}
\]
Indeed \(1-2/p>0\), \(m\ge n^{2/3}/2\), and \(\gamma_p(1-2/p)=(2/3)(3/2-2/p)\). Compressing through the top parent gives
\(\|1-Q_x\|_p\le C_p\delta h(b)\le C_p'\delta n'\).
Consequently
\[
 \delta^{-1}\|(1-Q_x)(L_{xy}-1)\|_p
    \le C_p(\delta n')^{1/2}\sqrt{n'}\le C_p .
\]
Here \(|1-Q_x|\le2\) was used to reach order \(2p\), with the order \(2p\) straight-strip bound on the framed chord and \(n'\le\beta^{1/4}\).

The closed pairing identity SEED71qe (6) now yields
\[
       \left\|\sum_l z_l A'_l\right\|_p\le C_p\|z\|_{\ell^1}
                      \qquad (d_0^* z=0)                          \tag{10}
\]
for real deterministic z with support endpoints in the box. Indeed
\(L_{xy}-1=Y_{xy}+(Q_y-Q_x)+(1-Q_x)(L_{xy}-1)\), and the gradients sum to zero.

### 5. Closing the implication with the original Wilson scores

For any face at distance at most \(n'\) use \(v,w,e=v_f^{n'},w_f^{n'},e_f^{n'}\). In
\[
      V_i^{n'}(f)=F_i(e)+\langle w,d_2 F_i\rangle+
                         F_i(d_1v)-Z_{v,i},
\]
the cochain \(d_1^* e\) is closed with first counting norm at most \(C/n'\), and \(\|e\|_{\ell^1}\le C\) by SEED69 (6). The four-link linearization and (10) give
\[
                          \|F_i(e)\|_p\le C_p(1/n'+\delta n') .
\]
For the other terms use SEED69 §§2–3 with the same root. The cube Taylor errors have p-norm \(C_p\delta n'\) in total. In each signed group \(\sum_j b_jY_jF_c(g_j)\) the first coefficient mass is \(O(n')\) with inverse-cube majorants, and the prefix rotation differences have \(2p\)-norm at most \(C_p\delta\sqrt{n'}\). These Y's are the incidence rotations, distinct from the dyadic differences in (9). At each incident face use the **prior** SEED69 (15) at auxiliary length \(16n'\), order \(2p\). This gives a point error at most \(C_p/\sqrt{n'}\), since \(2p(16n')^3\le\beta\) eventually for fixed p and the incident faces within \(2n'\) and their whole recursion fit inside \(16n'\le s\). Thus the total replacement price is \(C_p\delta n'\).

The signed auxiliary score sum costs \(C_p\delta n'\) by SEED69 (11). Its proof uses the original inverse-cube majorants at the two fixed-ratio cutoffs. In particular the weighted rotation derivative bound is \(C\delta\), the weighted double Hessian sum is \(C n'\), and for the p-norm v of this sum of scores the single integration gives
\[
          v^p\le C_p\delta n' v^{p-1}
                    +C_p\delta^2((n')^{3/2}+(n')^2)v^{p-2}.
\]
This uses only the ordinary integration with the original frame. It requires no instance of (4) at a higher order. Since \(\delta n'\le1/n'\), we have proved (5).

To initialize take \(n_0=\lfloor\sqrt{n_*}\rfloor\). SEED69 (15) at scale \(n_*\) gives the p-norm \(C_p/\sqrt{n_*}\) for initial displacements up to \(n_0\), since \(p n_*^3\le\beta\) eventually and the support fits with room. To return to \(n_0\), the bare second counting norm of the score cochain difference is \(O(1/n_0)\) by its inverse-cube tail. Use SEED69 (5) to obtain (4). Now iterate with \(n'=\min(n_*,\lfloor n^{\gamma_p}\rfloor)\). The number of steps is bounded in terms of p alone. Indeed before the terminal step the exponent is at least \((1+\gamma_p)/2>1\) for all sufficiently large n. This proves (4) at \(n_*\), and (7) there proves the perimeter statement.

For return to L use (6) with \(a=v_f^{n_*}-v_f^L\). At \(u=\min(L,n_*)\) the same tail sum as SEED71qf §2 gives
\[
      \|Z_{a,i}\|_p\le C_p(u^{-2}+\delta\sqrt{1+n_*}/u+
                                                \delta/\sqrt u)
                          \le C_p'/T .
\]
Here \(n_*\asymp T,\ L^2\ge c T\). This proves (1) for even p and hence for every fixed finite order by monotonicity.

### 6. The projected plaquette and its reflected copy

Retain **only the prescribed L-cutoff score** for this conditional calculation. Use the exterior of the open anchor box of radius \(d=\lfloor s/4\rfloor\) about the root, with conditional expectation \(E_d\). All original score supports, incident faces and paths are internal. For \(v=v_f^L,\ \partial_i=\delta D_{v,i}\), the identity SEED68b (3) is
\[
             E_d[(V_i^L(f))^2]
                 =E_d[F_i(f)^2-2\partial_i F_i(f)+D_{v,i}^2 S].
\]
The last two terms inside the expectation differ from their deterministic identity-link values by \(O_p(\beta^{-1})\) in ordinary p-norm for every fixed p. As in SEED68b (4), there is no linear imaginary error in the parallel projection at the root or in the real Hessian. Use the fixed \(2p\) strip moments and the weighted inverse-cube sum \(H(v)\le C\) centered **at the root**. Subtract unconditional means, sum over the three colors, and apply \(\sum_i F_i^2=\beta(2c_f-c_f^2)\), with \(\beta\|c_f^2\|_p\le C_p/\beta\) by the one-face moments. This gives
\[
 \left\|(E_d-E)\sum_i (V_i^L(f))^2
                -2\beta E_d(c_f-E c_f)\right\|_p\le C_p/\beta .
\]
By (1) at order \(2p\) the first term costs \(C_p/T^2\). This proves the first bound of (2).

Reflect the interior and the root face in the site plane \(x_3=s\) as in SEED68b §3. The reflected root face has the same orientation, and no action factor crosses both hidden sets, including the reanchoring of inverses. Given the common raw complement the interiors are independent. The one-box conditional means on that complement agree with the respective exterior means by the local conditional density. Multiply the two centered predictions, then use Cauchy and the first bound of (2) at both ends. Site reflection positivity gives the lower sign as in SEED69 §5. This proves (2).

## Not done / not checked

**GAP:** The constants and the coupling threshold depend on p. Neither the bootstrap nor the conditional calculation claims a cutoff-uniform growing moment range. The bound saturates at \(T=\lfloor\beta^{1/4}\rfloor\). It has no large-distance exponent beyond that scale. It supplies no bound on the earlier restored rows of the blind strip or on the full interface. Keep the finite cutoff at each fixed issued index before the prescribed outer returns.

## Resume here

To improve the scale further, test whether the nonlinear framed curl error and rotation terms admit a signed common correction. An ordinary fourth moment alone leaves their \(\delta n'\) price at the last step.
