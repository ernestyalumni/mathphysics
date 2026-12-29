# YM-SEED71qvzxnr. Direct determinant Hessian through grade four and its sixth-order contribution

## Result and hypotheses

This note uses the periodic fundamental SU(2) Wilson chart of SEED71qvzxnp (NP). Suffixes below abbreviate SEED71qvzx. Use MJ (3) with all twelve angle columns, NM §3, NO §3 at 80bc7ad89 and the actual laws of NP §§1–2. Take the additional NP condition \(2c<\zeta+\sigma\) when invoking its middle-mean proof. No selection of a chart image or shift of the pinned law is made.

Let \(L=\log t,\ W=\prod_i N_i,\ b\le N_i\le2b\), and use counting norms. Assume
\[
  \lambda=t^{-1/2},\qquad d=b^{-1}\asymp\lambda^{2+\sigma},
 \qquad\theta=d/\lambda,\quad r=\lambda^{1+c},\quad R=\lambda^\zeta,
 \qquad 0\le\sigma<c<\zeta<2/3 .
\]
In particular this allows \(c=\sigma+\tau,\ \zeta=\sigma+3\tau\) for \(0<3\tau<2/3-\sigma\). The angle and the three cutoffs are those of NP (1), with \(|a|\lesssim d\). On the ordinary co-closed slice write \(v=\lambda(x+y)\), \(x=z+m\). The soft, middle and high fields \(z,m,y\) occupy the disjoint bands in \(\rho_\infty\) below r, from r to R, and from R up. Fix a and z. First integrate y under the original high density at x, writing \(E_H\), and then m under its actual marginal at z, writing E. The complete log Jacobian is \(j_a(v)\). Write
\[
       D_J(x)=-\lambda^2 E_H\{j''_a(v)-(j'')_{\le2}(v,a)\},
\]
as in NP (10), with two v derivatives and weight one for v, two for a in the Taylor polynomial at zero.

**Conjectured**, conditional on the paper **Source-claims** listed below. The operator norm is taken **after** the expectations.
\[
      \boxed{\quad \|E D_J(x)\|\lesssim_L \lambda^5 R .\quad}        \tag{1}
\]
This is \(o(d^2)\), since \(1+\zeta-2\sigma>0\). At \(x=a=0\) the omitted coefficient in the formal high expectation satisfies
\[
     \|[\lambda^6]D_J(0)\|\lesssim_L1                                \tag{2}
\]
where the Taylor convention for the expectation is fixed-box Gaussian expansion. The coefficient at order five vanishes there. Thus replacing the truncated direct mean by the actual one and restoring the formal order-six constant each fit the soft tolerance. One does not estimate all uncontracted fifth and sixth derivatives by a logarithm.

We assume the following previous paper inputs. The letter L on a bound permits fixed logarithmic powers.

* Use the uniform complement inverse of NK §3 and the kernels in MJ §1. For a kernel of order \(-\nu\), \(\nu=0,1\), a smooth frequency piece at scale s has first norm \(O(s^{-\nu})\) and maximum entry \(O(s^{4-\nu})\) as in NA §4. The zero mode uses scale d and its actual column. A sharp rectangular truncation permits logarithms in first norm. These are kernel statements independent of the coupling.
* Use the high estimates NP (3)–(5), including the negligible boundary cost for fixed-degree integration by parts at fixed x. With \(G=P_H D^{-1},\ D=-\Delta_{\rm lat}\), and \(B=G(\nabla_y V-Dy)\), we use
\[
 \|E_H y\|_\infty+\sup_i\|(B)_i\|_{L^2(H)}\lesssim_L
         \lambda+\lambda^2/R^2=:b_1\ll R .                          \tag{3}
\]
The second term follows from NP §1 by writing \(B=\lambda G U_1(y)+G\mathcal U_2^+\) and using the first norm of G. In particular it is an individual-entry bound, with no random maximum required.
* For m use the centered linear tails in the D metric and the temporary estimate \(\|Em\|_\infty\lesssim\theta\), as in NM §3. For y use the corresponding centered tails at x. The argument does not use a soft curvature estimate. The proof of the middle estimates and any other contributions to the high Hessian remain separate.

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git ls-tree -r --name-only 8b18d4079 "$N" | grep -E '/YM-(R(369|373)-|SEED71qvzx(mj|n[akmopq])-)'
~~~

### 1. Two-sided bounds on the complement

Use \(P\) projecting to ordinary gradients and constant links. To avoid collision with B in (3), retain MJ's notation \(B_0,B_{\rm ang}\) only with their subscripts. The reduced determinant matrix and its inverse on this projected space are
\[
 \begin{split}
     M=I+\Delta,\qquad N=M^{-1},\qquad
     \Delta=P\{C-I+\operatorname{ad}(v)B_0+
                       (C+\operatorname{ad}(v)/2)B_{\rm ang}\}P ,
 \end{split}
\]
where \(C-I=O(|v_e|^2)\) is edgewise. Each term is a sum of \(P\,{\rm diag}(g)K\) for the finite list of fixed kernels \(K=KP\) in MJ. The angular terms have coefficient size \(O(d)\) and their nonconstant-in-v part has size \(O(d\|v\|_\infty)\). The \(C-I\) kernel has order zero. A unit mark \(M_h\) has this representation with coefficient list of bounded second norm and \(M_{hk}\) has bounded first norm at two unit marks. We write \(H'=P\,{\rm diag}(h')K\) for any such first-mark summand with \(\|h'\|_2\le C_0\). All estimates in this section are in every fixed moment of the joint law, uniform over these coefficient lists, which may be random.

Use dyadic rectangular frequency shells from d to order one. Let \(\Pi_s\) be a shell projector on the kernel side, including the constant block at the smallest scale. On the field side let \(v_q\) be a piece, splitting additionally at the actual band endpoints. We have
\[
      \|v_q\|_\infty\lesssim_L\lambda q+d,\qquad
                                \|v\|_\infty\lesssim_L\lambda .       \tag{4}
\]
Indeed the diagonal of the inverse Laplacian on the piece is \(O(q^2)\), centered maxima cost square root logarithms and sharp projection of the means costs logarithms. On H use \(b_1\ll R\le Cq\). The soft pieces obey (4) by the deterministic bound on z. Every piece remains co-closed.

We need
\[
 \begin{aligned}
 \|\Delta\Pi_s\|+\|\Pi_s\Delta\|&\lesssim_L\lambda+d/s,\\
 \|\Pi_s\Delta H'\|_{\rm HS}
       +\sup_{K,i}\|e_i^*K\Delta\Pi_s\|_2&\lesssim_L\lambda s+d+\lambda^2 .
 \end{aligned}                                                       \tag{5}
\]
For the first line let \(U_q=P\,{\rm ad}(v_q)B_0P\). Apply R369 (7) to this co-closed multiplier on a band bounded below by a constant times q, giving \(\|U_q\|\lesssim_L\lambda+d/q\). This uses the symmetry on the gradient-to-gradient block. On pieces \(q\ll s\) in the sense \(q<s/C_1\) for a sufficiently large fixed \(C_1\), either the input is at s or the output at s forces the input to be comparable to s. Use (4) with the bound \(C/s\) for the input kernel. This proves both orders for the linear part. For the pure angle term the multiplier is constant in space, so either order costs \(O(d/s)\). Its v-dependent correction costs \(O_L(d\lambda/d)\) on the full space. The remaining order-zero term costs \(O_L(\lambda^2)\).

For the second line use MJ (4) with the actual multiplier sizes on all terms except \(U_q\) with \(q>C_1s\). These sizes are \(O_L(\lambda s+d+\lambda^2)\). On such a larger q, in \(\Pi_s U_q P e_i\) smoothly restrict \(B_0P\) to the annulus comparable to q by frequency support. Its first norm costs \(C/q\). The column second norm of \(\Pi_s P\) is at most \(Cs^2\). Hence
\[
           \sup_i\|\Pi_s U_q P e_i\|_2
                              \lesssim_L(\lambda+d/q)s^2.
\]
For \(\Pi_s U_q H'\) split the final K at frequencies of order s. Its lower restriction has row second norm \(O(s)\), which suffices with \(\|U_q\|\). The other restriction has operator norm \(O(1/s)\), so use the column estimate against the second-norm diagonal first. For \(e_i^*K U_q\Pi_s\) smoothly restrict the first K to scale q. Use its first norm \(O(1/q)\), the diagonal in (4) and the row second norm \(O(s)\) for \(B_0P\Pi_s\). This proves (5).

Sum the products of the two rows of (5), inserting \(\sum_s\Pi_s=I\) between the deltas. Since \(s\gtrsim d\) and \(d\lesssim\lambda^2\), this gives
\[
 \|\Delta^2 H'\|_{\rm HS}+\|H'\Delta^2\|_{\rm HS}
       +\sup_{K,i}\|e_i^*K\Delta^2\|_2\lesssim_L\lambda^2 .          \tag{6}
\]
For \(H'\Delta^2\) sum the squared row bounds against the squared diagonal. Also \(\sup_i\|\Delta^2Pe_i\|_2\lesssim_L\lambda^2\) by the two-kernel column convolution of MJ (4) as in NP (6). One further mixed estimate matters for a three-plus-one split in the trace. Parseval gives
\[
        \|\Pi_s H'\Pi_u\|_{\rm HS}\le C\min(s^2/u,u),
           \qquad \|\Delta H'\Delta\|_{\rm HS}\lesssim_L\lambda^2.
                                                                    \tag{7}
\]
Indeed at each Fourier difference the pair of restrictions allows at most \(CW\min(s,u)^4\) terms. The terminal multiplier costs \(C/u\), and the unitary transform of the diagonal has bounded second norm and multiplication factor \(1/\sqrt W\). Multiply by \((\lambda+d/s)(\lambda+d/u)\) and sum. If \(s\ge u\) the summand is bounded by \(C(\lambda^2u+\lambda d+d^2/u)\), and if \(s<u\) use \(s^2/u\le s\) and the same bound with s.

### 2. Exact resolvent remainder and short cycles

The nonlocal Hessian equals
\[
                {\rm Tr}(N M_{hk})-{\rm Tr}(N M_h N M_k).
\]
Keep all terms with total inverse power at most three, meaning the total number of explicit deltas in the finite expansion of N. In the first trace use \(N=I-\Delta+\Delta^2-\Delta^3+\Delta^2 N\Delta^2\). The last term costs \(O_L(\lambda^4)\) by the row and column bounds of (6). For the second trace expand the first inverse through degree three with its exact fourth-order remainder. For each retained degree i expand the second inverse through \(3-i\), again with exact remainder. The discarded allocations are \((4,0),(3,1),(2,2),(1,3),(0,4)\), with bounded N factors in the corresponding gaps. They cost \(O_L(\lambda^4)\) in all cases.

* For \((4,0)\) split the fourth power on the two sides of that gap so two powers act on each neighboring mark, and use Hilbert–Schmidt pairing. The opposite bounded N causes no change.
* For \((3,1)\) put two powers on one mark, leaving one power on both sides of the other mark. Move any N within each gap to the interface between these two groups since N commutes with \(\Delta\). Apply (6)–(7). The reverse allocations are identical by cyclicity.
* For \((2,2)\) put a double power on the left of each mark and apply (6).

In each finite trace there are now at most five kernels, with a local diagonal before each. Adjacent projections P can be included in the kernels since \(KP=K\). A dyadic term with kernel scales \(s_1,\ldots,s_l\) and inverse orders \(\nu_i\in\{0,1\}\) costs, in absolute rooted sum,
\[
       C_L (\min_i s_i)^4\prod_i s_i^{-\nu_i}.                     \tag{8}
\]
Put the minimum-scale line in maximum norm and open the remaining path, using the other first norms. This works from any root, so the two unit marks use row and column Cauchy, or the first norm of their local product when on the same vertex, bounded by \(\|h\|_2\|k\|_2\). When taking expectations, one can first bound the mean product at any specified inserted positions.

Cycles with at most four inverse-order kernels therefore have bounded rooted sums up to logarithms. This includes **every** term with at most two deltas, the single trace with three deltas, and a double trace with three deltas when any kernel has order zero. In the last two cases one has at least three vanishing factors from the deltas. For these short cycles and the local one-link Hessian expand all smooth local coefficients at zero through ordinary total degree three. The remainder costs \(O_L(\lambda^4)\) by (4). Besides the required terms of weighted degree at most two, only the following need consideration.

* Ordinary quadratic terms involving a and v have mean \(O_L(d\lambda R)\), since \(\|E_H v\|_\infty\lesssim_L\lambda R\) uniformly at x by (3) and the cutoffs. A quadratic term in a alone costs \(O(d^2)\).
* At ordinary cubic degree any angular factor costs at most \(O_L(d\lambda^2)\) for the whole term. The pure cubic is a trilinear form on v entries. If one of them is a low or middle entry it gives \(O_L(\lambda^3 R)\). The all-high case is treated in §4.

For a length-five trace with at least one order-zero kernel the same Taylor argument is applied after fixing its kernel types. In particular a delta with kernel \(C-I\) multiplying the identity projection starts at ordinary degree two. No cycle of that type requires a fifth-order rooted bound.

### 3. The five inverse-order factors

Consider the remaining double trace with three deltas. Each delta is a linear \(U_q\) summed over bands, or has an angular multiplier of size \(O_L(d)\). Here and below fixed kernel pieces are separated before using the estimate, so that the order-zero case is already accounted for. For a length-five cycle (8) costs at most \(C_L/\max_i s_i\). At a vertex occupied by one \(U_q\), at least one of its two incident kernels must have frequency of order q or greater. Indeed their Fourier difference belongs to the support of the multiplier, with the same conclusion for shell pieces of the field. This is a support assertion **before** absolute values, with no restriction needed on the two external marks. It gives a rooted cost
\[
         C_L/q,\qquad q=\max\{\text{linear inserted field scales}\},
                                                                    \tag{9}
\]
using \(q=d\) when there are none. In detail, one can first dyadically split every kernel, delete every impossible scale tuple in the original signed trace, then use (8) on the remaining multilinear tensors tested on the indicated field bands. It is not necessary to localize each entry of a product of fields after applying an absolute-value estimate.

A term with at least one angular delta now costs at most
\[
              C_L\,d(\lambda q+d)^2/q\lesssim_L\lambda^4.
\]
For three linear deltas and a changed mark coefficient, there is an extra factor \(O_L(\lambda)\) from subtracting the value at zero. Use
\[
      \lambda(\lambda q+d)^3/q\lesssim\lambda^4
\]
since \(q\gtrsim d\). This justifies retaining only the two origin mark coefficients in the remaining pure cubic.

If \(q\lesssim R\), the three fields cost \(O_L((\lambda q+d)^3/q)\lesssim_L\lambda^3 R\) including the kernel bound. In fact the two endpoint costs \(\lambda^3 q^2\) and \(d^3/q\) are bounded by \(O(\lambda^3 R^2+d^2)\), and \(d^2\ll\lambda^3R\). If \(q\gtrsim R\) and some field is in S or M, the cost is \(O_L(\lambda R (\lambda q+d)^2/q)\lesssim_L\lambda^3R\). These estimates also cover incomplete shell pieces. All that remains in the calculation is a cubic in y.

### 4. The signed all-high term

Fix x and take three high pieces \(Y_1,Y_2,Y_3\) of y at any specified positions, in scale order \(q_1\le q_2\le q_3=q\). The unit vectors specifying the entries include the corresponding sharp field projections. Integrate by parts on the **first** entry. In component notation the identity is
\[
    E_H[Y_1Y_2Y_3]=G_{12}E_H Y_3+G_{13}E_H Y_2
                              -E_H[B_1Y_2Y_3]+O(t^{-\infty}).
\]
Here \(G_{ij}\) has the indicated band projections and \(B_1\) is the corresponding band-projected entry of B.
Its second moment norm is \(O_L(b_1)\) by (3) and the logarithmic first norm of the band projector. Each \(G_{ij}\) costs \(O(q_i q_j)\) by its diagonals. Each mean costs \(O_L(b_1)\), and the fourth moment norms of \(Y_i\) are \(O_L(q_i)\). Consequently
\[
          \sup_{\text{positions}}|E_H[Y_1Y_2Y_3]|
                                         \lesssim_L b_1 q^2.
\]
Insert this entrywise bound **after** the support deletion of §3. Its product with (9) is \(O_L(b_1 q)\lesssim_L R\). The shorter cycles need no inverse q and satisfy the same final estimate. Thus the full signed cubic costs \(O_L(\lambda^3R)\) before the outside factor \(\lambda^2\). The error is uniform over the actual middle input. Combining it with §§1–3 proves (1). In particular the field average in the cubic must precede the norm. The estimate on individual entries of B would not justify replacing B by a maximum in a random test.

### 5. Restoring the fixed-box sixth coefficient

Use \(x=0,a=0\). In this paragraph \(Y\sim N(0,G)\) on the high space. Write \(j_l\) for the ordinary lth derivative of \(j_0\) at the origin. Translation kills its linear term on H. The first odd action coefficient is \(C_3(Y)=S_3[Y,Y,Y]/6\), with the convention of NP §1. The omitted sixth coefficient of the direct term is precisely
\[
 [\lambda^6]D_J(0)[h,k]
  =-\tfrac1{24} E_\gamma j_6[h,k,Y,Y,Y,Y]
     +\tfrac16 E_\gamma j_5[h,k,Y,Y,Y]\, C_3(Y).                   \tag{10}
\]
The order-five constant is odd. In (10) the order-one correction to the density is \(-C_3\), with zero expectation, and the sign of \(D_J\) is negative. No other terms enter from the normalization. These are the omitted terms of the **direct mean only**, not the covariance contributions to the Hessian.

For the quartic expectation split the four Y entries into shells with \(q_1\le q_2\le q_3\le q_4\). Their product costs at most \(C\prod_i q_i\) by Gaussian moments. At length six the marked tensor is a cycle with six separate vertices, four of them single Y inputs. The largest kernel scale is at least \(c_0 q_4\) by support, and at least two kernel scales are at least \(c_0 q_1\), since one edge can cover at most two of the four vertices. Thus (8) costs at most \(C_L/(q_4 q_1)\). At length five there is at most one combined pair among the six slots, leaving at least two singleton Y vertices, so (8) costs at most \(C_L/q_1\). Shorter cycles and the local term cost logarithms. This proves the first bound in (10) without an absolute estimate on a bare six-line tensor.

For the second term again project the three Y entries by scale in increasing order. Gaussian integration by parts on the first entry pairs it either to another entry or to \(C_3\). The other pairings are zero because \(E_\gamma[Y_i C_3]=0\), by translation invariance and the exclusion of zero from H. The remaining term is
\[
        E_\gamma[T_1(Y)Y_2Y_3],\qquad
            T(Y)=G S_3[Y,Y,\cdot]/2 ,
\]
where \(T_1\) uses the shell of the first entry. Its individual second moment norm costs logarithms by the Gaussian part of NP (4) and the band projection. Directly, the expectation is zero by translation and the squared norm costs at most a constant times \(\|G^{1/2} S_3[G e_i] G^{1/2}\|_{\rm HS}^2\) for an unprojected entry. This is \(O_L(1)\) by the inverse-fourth convolution and \(\|G e_i\|_2^2=O_L(1)\). The other entries cost \(O(q_2 q_3)\) together. A five-line term has all five inputs separate, so its rooted bound costs at most \(C_L/q_3\). The short cycles again cost only logarithms. This proves (2).

## Checks and scope

The sensitive points are the two orientations in (5), the mixed Hilbert–Schmidt estimate (7), deleting impossible kernel scales before the signed estimate, and distinguishing (10) from the omitted covariance inputs. The integrated estimate uses actual conditional moments, while the sixth-order constant uses a fixed-box Gaussian identification only. **GAP.** The calculation does not give a bound on the rest of the three-loop Hessian, a chart placement claim or any continuum gap.
