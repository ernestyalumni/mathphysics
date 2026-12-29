# YM-SEED71qvzk. Two boundary scores for the normalized Wilson contrast

## Result

Use the Poisson cut on spatial sides \(2m\), the scalar cost \(K(t)\) and the normalized response \(\mathcal R_P(x)=-tK'(t)\) of SEED71qvzg (1)–(3),(22), with \(x=\sqrt\beta t\). Assume \(m\ge\beta\to\infty\). For fixed positive \(\alpha,\gamma\) I get
\[
\begin{array}{ll}
 \displaystyle\sup_{x\ge\beta^{-\alpha}} K(x/\sqrt\beta)
        =O_{\alpha,\gamma}(\beta^{-\gamma}),
      &\alpha<1/10,\qquad\gamma<(1-10\alpha)/3,\\[2pt]
 \displaystyle\int_{x\ge\beta^{-\alpha}}|\mathcal R_P(x)|\,d\log x
        =O_{\alpha,\gamma}(\beta^{-\gamma}),
      &\alpha<2/23,\qquad\gamma<(2-23\alpha)/6 .
\end{array}                                                        \tag{1}
\]
Thus the original signed integral can be restricted further. For instance, using SEED71qvzi (7),
\[
  K_m=\int_{m^{-8}}^{\beta^{-99/1000}}\mathcal R_P(x)\,\frac{dx}{x}
            +O(m^{-3/2}+\beta^{-1/400}).                            \tag{2}
\]
For an absolute variation bound at the upper end one can use \(\alpha=43/500,\ \gamma=1/400\). Equation (2) uses the signed endpoint at the smaller upper cutoff. The first gain comes from applying the signed point recursion of SEED69 right up to a free end of the cylinder. The second comes from interpolating the ends separately. The contrast vanishes on **both** Gaussian edges of the interpolation square, even though the individual normalizers need not be close to one.

## Labels

**Conjectured** pending independent review. **Source-claims** for the point kernels, Wilson face and strip moments, and the transfer representation. Author-side readers checked the folding, pivot order and powers. They pointed out the reflected mixed-face conjugation and proposed the two-parameter subtraction. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git show 04eccf7db:"$N/YM-SEED69-common-frame.md"
git show 04eccf7db:"$N/YM-SEED71qvzg-poisson-seam.md"
git show 04eccf7db:"$N/YM-SEED71qvzi-signed-heat.md"
git show 779d84d7e:"$N/YM-SEED71qvzg-codex-gradient.md"
git show 779d84d7e:"$N/YM-SEED71qvzg-codex-shelling.md"
~~~

Call the original Poisson note A. The last two notes supply the depth-first frame and the entropy and differentiated-test arguments. Below I give the details of their use with the new errors.

### 1. The finite patch at each free end

Put
\[
 x_*=\beta^{-\alpha},\qquad p=2\lceil\beta^\alpha\rceil,\qquad
 \delta=\beta^{-1/2},\qquad k=\lceil\beta^{3/5}\rceil,\qquad
 J=\lfloor(\beta/(2p))^{1/3}\rfloor .
\]
All ordinary norms in §§1–2 refer to the unmodified open Wilson law of A (3)–(4). Write \(W_b=1/2\) on tangential end faces and 1 elsewhere. Use inward depth at the two ends, reversing the corresponding links at the far end. Work in disjoint lifts at each end, with depth first and then the spatial axes in the tree order. For an actual link \(e=(v,w)\), write \(L_e=g_v U_e g_w^{-1}\) in this frame. The framed scaled face is \(F(f)=\delta^{-1}\operatorname{Im}L_f\), with \(L_f\) the oriented product. At distances through J, for every \(q\ge2\),
\[
       \|L_e-1\|_q\le C\delta\sqrt{qJ},\qquad
       \|L_f-1\|_q\le C\delta\sqrt q.                               \tag{3}
\]
Indeed the step appended to a path only passes through later **spatial** runs, so A (4) applies also to a normal step and to translated paths.

On the end plane the frame agrees with the actual tree for the first k pivots. Bases with nonnegative coordinates, third coordinate positive and base sum at most b give at least \(2\binom{b+2}{3}\) ordinary nontree edges in directions one and two for \(b<2m-1\). Each pivot base differs by one step. Thus all retained bases and paths are within \(O(k^{1/3})=o(J)\), even with arbitrary fixed ties. Use the same lower-corner orientation at both ends. Inverting both members of a pair preserves its seam factor.

For a deterministic real cochain a on the actual links let \(D_{a,i}\) be the left variation by \(a(e)g_v^{-1} i g_v\), with i a unit coordinate color. Set
\[
 \partial_{a,i}=\delta D_{a,i},\qquad
 Z_{a,i}=\delta^{-1}D_{a,i}\sum_f W_b(f)c_f,\qquad
 c_f=1-\operatorname{Re}U_f .
\]
The path to the positive tail either misses e or ends with its inverse. Hence each term is divergence free, in the latter case by a right variation. Integration by parts gives \(E[Z_{a,i}H]=E[\partial_{a,i}H]\). Parallel variations change the framed links by site rotations about the common axis and direct insertions on the links. In a real face trace the site terms cancel, also after one parallel derivative, since they commute with the insertions. The absolute mixed action Hessian is bounded by the sum over faces of the two incident absolute coefficient sums multiplied together. Here \(W_b\le1\). As in SEED69 (5), testing with odd powers gives \(\|Z_{a,i}\|_q\le C\sqrt q\,\|a\|_2\) with the counting norm on the right.

### 2. A boundary version of the signed point recursion

For an actual face f let \(v=v(f,r),w=w(f,r),e=e(f,r)\) be the **full-lattice** SEED69 cutoff cochains at radius r, so that
\[
 v=\chi_{f,r}d_1^*A_4^{-1}\delta_f,\quad
 w=\chi_{f,r}d_2 A_4^{-1}\delta_f,\quad
 e=\delta_f-d_1v-d_2^*w .
\]
Here \(A_4\) is the scalar lattice Laplacian on faces. Reflect through the depth-zero plane, including the orientation of cells, by \(\theta\). Use the actual cochain
\[
                    a(f,r)=(v+\theta v)|_{\rm actual}.
\]
In particular plane tangential coefficients are doubled. This is a sum even for a source off the plane. Let \(r_0=\lfloor 2^{-20}J\rfloor\). For every retained scalar entry at either end,
\[
              \|F_i(f)-Z_{a(f,r_0),i}\|_{2p}
                           \le C\sqrt{p/J}.                         \tag{4}
\]

Extend the **links** to the negative half by literal pullback, taking the inverse for a reversed bond. Use the reflected vertex frames. Write \(\widetilde F\) for the resulting full face field. The full Hodge identity gives
\[
 F_i(f)-Z_{a,i}=\widetilde F_i(e)
     +\langle w,d_2\widetilde F_i\rangle+\widetilde F_i(d_1v)-Z_{a,i}.
\]
The first term has q-norm at most \(C(\sqrt{qJ}/r+\delta qJ)\) by the four-link linearization, (3), \(\|e\|_1\le C\) and \(\|d_1^*e\|_1\le C/r\). These last two deterministic bounds are SEED69 (6). There is no summation boundary on the lift.

On a negative mixed face the reflected path can start at the **other** endpoint of the normal bond. Its imaginary part then equals the oppositely oriented actual vector conjugated by that framed bond or its inverse. In the third term change to the reflection with orientation sign alone at cost
\(C\delta q\sqrt J\,\|d_1v\|_1\le C\delta qJ\)
by (3) and the inverse-fourth differences giving \(\|d_1v\|_1\le C\log(2r)\). Tangential faces require no such change. Now the pairing is exactly \(\langle W_b d_1 a,F_i\rangle\), since reflection commutes with the oriented curl, off-plane cells have paired images and the factor \(1/2\) cancels the doubling on fixed faces.

For the cube term use the six three-step paths of the differentiated comparison §1 on the literally mirrored field. The successive loops telescope. Their alternating first-order sum contains the six faces with prefixes of length at most one. The products of two face chords cost \(C\delta q\) per cube after scaling. Removing the prefixes leaves rotation differences times faces. For negative mixed entries keep the base-changing rotation in the coefficient of that difference. The action comparison \(\langle W_b d_1 a,F_i\rangle-Z_{a,i}\) has the prefix differences of SEED69 §2, ending just after an inverse traversal and before a positive one. Thus the errors left over are boundedly many groups
\[
                  \sum_j b_jY_j F_c(f_j)
\]
and a remainder of q-norm \(C\delta q J\), for one fixed color c in each group. Each \(f_j\) is an actual face. Coefficients are bounded by \(C\langle z_j-z_f\rangle^{-3}\) with \(\langle z\rangle=1+|z|_\infty\), total absolute sum \(Cr\), and bounded multiplicity per physical base \(z_j\). Indeed folding cannot increase distance to an actual center except for bounded anchor shifts. Each \(Y_j\) is a bounded local rotation difference, possibly times another rotation, with q-norm \(C\delta\sqrt{qJ}\).

At every subsequent radius \(r'\le r\), put \(a_j=a(f_j,r')\) in the same frame. All these actual cochains have the same inverse-cube bounds about their physical centers. The argument of SEED69 (12)–(14) applies with absolute majorants. The convolution of two inverse cubes in four dimensions is bounded by an inverse square, summable along any of the four straight runs. Thus the diagonal derivatives \(\partial_{a_j,c}Y_j\) cost \(C\delta\) and the absolute derivatives of \(Y_k\) summed with weights \(|b_j|\) cost \(C\delta\), uniformly in k. The inverse-square bound also dominates the parallel mixed Hessian \(|\partial_{a_j,c}Z_{a_k,c}|\) at the two-center distance by bounded incidence. Its double sum with weights \(|b_jb_k|\) costs \(CJ\), using the uniformly bounded convolution of an inverse square and an inverse cube and \(\sum|b_j|\le CJ\). All majorants precede taking norms. For \(u=\|\sum b_jY_j Z_{a_j,c}\|_q\), one integration gives
\[
 u^q\le C\delta J u^{q-1}
           +C q^2\delta^2(J^{3/2}+J^2)u^{q-2}
\]
as in SEED69 §3. The crossed derivative uses \(\|Y_j Z_{a_k,c}\|_{q/2}\le C\delta q\sqrt J\), and the Hessian term uses \(\|Y_jY_k\|_{q/2}\le C\delta^2 qJ\). Consequently \(u\le Cq\delta J\).

Use \(q_l=2^l(2p),\ r_l=\lfloor 2^{-20-l}J\rfloor\) down to a fixed large radius. At each level take the maximum \(u_l\) of the residual norms over the deterministic list reached from the preceding level. Total displacement is at most \(3\sum_l r_l\) for large enough terminal radius, well inside J from the original \(o(J)\) patch. Substitution of the scores just estimated and Hölder on the remaining rotations give
\[
 u_l\le C(\sqrt{q_l J}/r_l+\delta q_l J)
                 + C r_l\delta\sqrt{q_lJ}\,u_{l+1}.
\]
The terminal bound is \(C\sqrt{q_l}\) by (3) and the score estimate. Since \(2pJ^3\le\beta\), the source costs \(C2^{3l/2}\sqrt{p/J}\) and the multiplier is at most \(C2^{-l/2}\). Iteration proves (4), with a constant independent of p. No reflected link was treated as an independent variable.

### 3. Two independent interpolation parameters

Relabel the scalar entries by i, writing \(j(i)\) for the pivot number. Write \(\partial_i,Z_i\) for the variations and scores of (4), distinguished from ordinary Euclidean derivatives \(\nabla_i\) of tests. Set \(\Pi=d_1d_1^*A_4^{-1}\) on full-lattice faces. Its Fourier multiplier is an orthogonal projection away from frequency zero. Let \(\Gamma\) be \(2\Pi\) restricted to the retained faces on the plane, repeated independently over colors, ends and cylinders. With this convention
\[
 R_i=F_i-Z_i,\qquad E_{ij}=\partial_i F_j-\Gamma_{ij},\qquad
 \|R_i\|_{2p}\le C\sqrt{p/J},\qquad
 \|E_{ij}\|_{2p}\le C\delta\sqrt{pJ}.                              \tag{5}
\]
In the same end all incident edges of each retained square are in every retained cochain plateau for sufficiently large \(\beta\), by §1. Hence \(d_1a\) there is exactly twice the full projection entry. The direct differentiated product differs from that incidence in its own color by at most a constant times the local framed chords by (3), with the same error in the other colors about zero. Changing the frame contributes a commutator of size \(C\delta |F_j^{\rm vec}|\), since the inverse cube is summable along the path. For opposite ends the derivative vanishes, even on all score coefficients, residuals and derivative errors of the other end. The lifts, frames and their incident faces are disjoint. The underlying fields in the two end patches of one cylinder can still be dependent.

In A (3) start with the one-cylinder or the two-cylinder law as appropriate, and restrict to the first k factors with the rational pairing of A (7). Denote this product by h. On *every* left end replace F by
\(V_-=\sqrt{s} F_-+\sqrt{1-s} G_-\)
and on *every* right end by
\(V_+=\sqrt{t'} F_++\sqrt{1-t'}G_+\).
Here \(G\) is centered Gaussian of covariance \(\Gamma\), independent of the Wilson draws, and \(s,t'\in[0,1]\) are independent parameters. Use \(Z=E h(V)\), with subscripts A and B for the two normalizers. Write \(u=\log x,\ S=(\log h)_u\) with the input held fixed and use \(E_h\) for normalized tilt by h. On the whole square and for \(x\ge x_*\),
\[
 -\log Z\le E[-\log h]\le C\sum_{j\ge1}\log(1+C/(xj)^2)\le Cp .
                                                                    \tag{6}
\]
This follows by Jensen and (3), \(\|\Gamma\|\le2\), and integration of the decreasing summand from zero. For any variable Y, \(E_h|Y|\le C\|Y\|_{p/2}\) by Hölder, since \(h\le1\). Constants are uniform in the parameters. In particular
\[
 (E_h|UV|^2)^{1/2}\le C\|U\|_{2p}\|V\|_{2p}
\]
without a factorization assumption.

For the deterministic test g at the current parameters define the left operator
\[
 {\cal L}_-g=\frac1{2\sqrt{s}}\sum_{i\in-}R_i\nabla_i g
         +\frac12\sum_{i,j\in-}E_{ij}\nabla_{ij}g ,
\]
with the analogous right operator using \(t'\). In the following products the spatial derivatives act only on g. For h independent of \(s,t'\) at fixed argument,
\[
 Z_s=E{\cal L}_-h(V),\quad Z_{t'}=E{\cal L}_+h(V),\quad
 Z_{st'}=E{\cal L}_-{\cal L}_+ h(V).                               \tag{7}
\]
Indeed the left derivative inserts \(F_i/(2\sqrt s)-G_i/(2\sqrt{1-s})\). The score part of F integrates by parts to give \(\partial_i F_j/2\) against the spatial Hessian. The Gaussian subtracts \(\Gamma_{ij}/2\). Repeating on the right leaves every left coefficient unchanged by the disjointness in (5). These equalities hold for interior parameters. Singular Gaussian covariances cause no problem by writing G as a linear image of independent normals.

Put \(a_i=x_*^{-1}/j(i)\), \(A_1=\sum_i a_i\le C p\log(2k)\), and
\[
       e_G=A_1\sqrt{p/J}+A_1^2\delta\sqrt{pJ}.
\]
For \(g=h/Z\), Euclidean derivatives of orders 1 through 4 are bounded by \(C(h/Z)\prod a_i\), allowing repeated indices. This follows by scaling the argument of each rational factor and using the bounded ratios of the derivatives of \((1+|z|^2)^{-2}\) to itself. Equations (5)–(7) bound \(|Z_s/Z|\) by \(C e_G/\sqrt s\), and \(|Z_{st'}/Z|\) by \(C e_G^2/\sqrt{st'}\). Therefore
\[
          |(\log Z)_{st'}|\le C e_G^2/\sqrt{st'} .                 \tag{8}
\]

Crucially \(K_R=2\log Z_A-\log Z_B\) vanishes on \(s=0\) and on \(t'=0\). If either end is Gaussian, the two inputs within one cylinder are independent and the two crossed factors in B then use disjoint independent inputs, with their respective A laws. This uses the actual same-cylinder joint law at the other parameters. Integrate (8) over the square to obtain
\[
                    |K_R(1,1)|\le C e_G^2 .
\]
This double difference uses the two **log** normalizers. A sum of their separate absolute changes would cost a first power of \(e_G\).

### 4. Integrated derivatives and the change of model

At any point of the square use also \(g=(h/Z)(S-E_h S)\). Its spatial derivatives through order four have the preceding bounds multiplied by \(C(1+|S-E_h S|)\). Indeed the contribution of a pair to S is \(4|z|^2/(1+|z|^2)\) in the same rescaled variable z. The operators in (7) are independent of u, so the u derivatives of the three normalized derivatives in (7) are given by the corresponding operators on this new g. Cauchy under the tilt, including the product estimate following (6), yields
\[
    |(\log Z)_{ust'}|\le C e_G^2(1+\sqrt{\operatorname{Var}_h S})/\sqrt{st'} .
                                                                    \tag{9}
\]
The product term from differentiating \(Z_s Z_{t'}/Z^2\) uses the extra variance factor only once. The integrals extend to the edges by continuity of the normalizers and their u derivatives at each fixed cutoff, with (8)–(9) integrable. All differentiations inside the square are justified by the finite Wilson measure, bounded rational derivatives and finite Gaussian moments.

For the rational family, the exact family of A (3), and geometric interpolations at the Wilson endpoint between those two families, write \(f=\log E h\) in their respective coordinates. Uniformly
\[
   \int_{\log x_*}^\infty\operatorname{Var}_h S\,du\le Cp.           \tag{10}
\]
Here \(f_u=E_h S\ge0\) integrates to at most \(Cp\) by (6), also valid for the exact weight after adding \(C\beta/(x^2N^2)\) for the three free coordinates, \(N=(2m)^3\). Use \(f_{uu}=E_h S_u+\operatorname{Var}_h S\) and \(f_u(\infty)=0\). For rational factors \(|S_u|\le2S\). For exact factors of A §5 with \(y=xj/\sqrt\beta\le1\), use the same bound up to a constant. For \(y>1\) use \(Cc_j/y^2\), where \(c_j=1-X_j\cdot Y_j\) for the paired endpoints. By the tilt bound and \(\|\beta c_j\|_p\le Cp\) on pivots, the latter total expected price is bounded by
\(C[p/(\sqrt\beta\,x)+\beta/(x^2 N^2)]\)
using \(\sum_{j>1/t}j^{-2}\le Ct\). This integrates to \(O(p)\). Geometric interpolation takes convex combinations of the fixed-input scores and their derivatives, with the same tilt bound. This proves (10). On \(\log x_*\le u\le\log\beta\), integrate (9) over the square and use Cauchy in u with (10). The absolute variation of \(K_R(1,1)\) there is bounded by
\(C e_G^2(\log\beta+\sqrt{p\log\beta})\).

It remains to pay the exact-to-rational change, now including its derivative. For either arm pattern write D for log exact minus log rational on Wilson draws. Uniformly on the window,
\[
 \|D\|_p+\|D_u\|_p\le C\left(x_*^{-2}(p/k+\beta/N^2)
                           +(x_*^{-2}p^2+kp)/\beta\right)
                    \le C\beta^{\alpha-2/5}=:e_L .                \tag{11}
\]
For dropped indices use the absolute bounds \(Cc_j/y^2\) on both the log and the score. For a retained index compare
\(d=c_j/(\cosh y-1)\) and \(b=|F_j-F'_j|^2/(xj)^2\)
with primes denoting the paired vector. The function \(2/y^2-1/(\cosh y-1)\) and its log derivative in the sense \(y\,d/dy\) are bounded. Also
\(2\beta c_j-|F_j-F'_j|^2=\beta(\operatorname{Re}X_j-\operatorname{Re}Y_j)^2\)
has p-norm \(O(p^2/\beta)\) by (3) or A (4). Thus \(|d-b|+|d_u-b_u|\) costs \(C[p/\beta+p^2/(\beta x^2 j^2)]\) in p-norm. Passing to the log keeps the order since \(|b_u|=2b\) and the denominators are at least one. Summation gives (11), using \(\alpha<1/10\).

With \(h_\lambda=h_R\exp(\lambda D)\), the derivative of the log normalizer in \(\lambda\) is \(E_{h_\lambda}D\). Its u derivative is
\(E_{h_\lambda} D_u+\operatorname{Cov}_{h_\lambda}(D,S_\lambda)\).
By (6),(10)–(11) the log price is \(C e_L\) and the variation price up to \(x=\beta\) is \(C e_L(\log\beta+\sqrt{p\log\beta})\). Beyond that, the exact normalizers increase to one and their remaining negative logs are \(O(\beta^{-2})\) by A §3.

Finally,
\[
 e_G\le C\big(\beta^{(10\alpha-1)/6}\log\beta
                +\beta^{(7\alpha-1)/3}\log^2\beta\big).
\]
The first power dominates in the range of (1). The exponent \(\alpha-2/5\) of \(e_L\) is strictly below \((10\alpha-1)/3\). The signed cost is \(O(e_G^2+e_L)\) and the absolute cost has the additional factor \(O(\log\beta+\sqrt{p\log\beta})\) plus the large-x tail. Absorbing logarithms proves (1).

### 5. A trial vector at positive smoothing

The same proof constructs a vector capturing almost the full tilted trace on this window. Let \(\nu\) be the law in pivot coordinates obtained by taking a **single** end Gaussian of covariance \(\Gamma\) in (5), assigning \(\exp(\delta G_j)\) to its first k quaternions and identity to every other coordinate. Use the spherical Poisson semigroup \(S_t\) of A (1). The trial is
\[
    u_t=\frac{S_{t/2}\nu}{\|S_{t/2}\nu\|_2}.
\]
It is well defined by the smooth positive kernel at \(t>0\). Let \(A=E R_x(X,Y)\) be the actual same-cylinder expectation of A (3). Use independent \(V,V'\sim\nu\), independent also of that cylinder, and put
\[
 H=E R_x(V,V'),\qquad Q=E R_x(X,V)R_x(Y,V').
\]
Symmetry and the semigroup identity give
\[
 \frac{\langle u_t,B_tu_t\rangle}{\operatorname{Tr}B_t}
       =\frac{Q}{AH},\qquad
 0\le\log\frac{AH}{Q}\le C(e_G^2+e_L).                           \tag{12}
\]
Indeed the Poisson kernel is a common constant times \(R_x\). The trace equals that constant times \(\langle 1,C_m1\rangle A\), while the squared norm in the trial normalization equals the constant times H. The unnormalized matrix element has the squared constant times \(\langle 1,C_m1\rangle Q\). The lower bound for the log follows from positivity.

For the upper bound interpolate the rational versions of these three expectations. In Q vary the two Wilson ends by the same parameters as in A and use two additional independent Gaussian lists as fixed comparison inputs. The rational version of \(\log A+\log H-\log Q\) vanishes on both Gaussian edges. Indeed the replaced end then pairs with its comparison list to give H, independently of the other pair which gives A. Equations (7)–(10) still apply since the additional lists are spectators for the Wilson integrations by parts. At the actual corner the model change (11) holds also for H and Q. For a Gaussian entry,
\[
 |\delta^{-1}\operatorname{Im}\exp(\delta G_j)-G_j|
     \le C\delta^2|G_j|^3,\qquad
 1-\operatorname{Re}\exp(\delta G_j)\le C\delta^2|G_j|^2.
\]
Thus the scaled squared difference costs an additional \(O(p^2/\beta)\) in p-norm, by the bound \(|\delta^{-1}\operatorname{Im}\exp(\delta G_j)|\le |G_j|\). Dropped trial entries equal identity. The entropy, derivative and large-x bounds of §4 apply. This proves (12) and the absolute variation rate of (1) for the **actual log retention loss** \(\log(AH/Q)\). In particular the fraction of tilted trace outside the trial line vanishes uniformly on the pointwise window.

## Not done / not checked

**GAP.** Equation (2) leaves a growing interval in \(\log x\). It gives no upper bound below 0.061 for \(K_m\), no matched continuum estimate and no mass gap. The projection of SEED71qvzj approximates the *total* signed integral by another finite contrast, with a vanishing additive error. Passing that compression through all intermediate normalized tilts would need a separate estimate. The point bound in (4) uses ordinary open weights, and (6) pays for the tilt only on the stated window.

## Resume here

The gain from (8) survives because the variations at one end fix all the opposite-end errors before the second integration by parts. Extending it inward requires estimates on both ends under a more concentrated seam factor. In this proof the term \(p\log(2k)\sqrt{p/J}\) already reaches order one at the level of powers when \(\alpha=1/10\). Squaring it improves the rate away from this boundary and leaves the same limiting exponent for the signed window.
