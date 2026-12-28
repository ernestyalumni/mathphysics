# YM-SEED41. Compatible Wilson annuli and an endpoint subtraction

## Result

A product of normalized annular transfers gives the exact first-mask likelihood. At every intervening skin the incoming and outgoing functions are paired under **one** Wilson marginal. One can work throughout on gauge orbits. Two tests use that product.

* The first propagates two-copy determinants with their signs intact and pays discarded path mass once. Its error has no boundary dimension factor.
* The second subtracts a nonnegative function of the two ends, paying its first moment under independent ends. The remaining square uses the full compatible product. Optimizing this test bounds the desired prediction G from above and costs at most \(81G/16\). It can be much cheaper than the unmodified squared norm.

Section 5 gives an explicit finite-rank approximation with absolute prediction error budgets. No large-volume estimate of the remaining contraction is assumed.

## Labels

**Conjectured** pending independent paper review. **Source-claims** for the geometry, first-mask implication and binary convention of SEED4, SEED12 and SEED38–39. SEED9 conditions on unordered pairs along the path. Here we integrate out the intermediate pairs before squaring. R552ca uses singular values with two fixed pins for a different event. Two author-side readers checked the scalar and operator bounds and the separate gauge and rank arguments. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED4-first-mask SEED9-two-ended SEED12-infrared SEED38-marks SEED39-cycles SEED40b-redundancy R552ca-pinned-powers
do
    git show 6977ae238:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. The middle measure

Use the ordinary periodic SU(2) Wilson field on sides \(4s,8s,8s,8s\), \(s\ge8,\ \beta\ge1\), with probability Haar and factors
\(\exp[\beta(\operatorname{ReTr}U_f/2-1)]\).
Take \(S_i=\partial_i\), all positive links anchored on the boundary of \([-i,s-1+i]^4\). Write \(\mu_i\) for its actual marginal, and
\[
 k_{ij}(x,y)=\frac{dP_{S_i,S_j}}{d(\mu_i\otimes\mu_j)}(x,y),
 \qquad (K_{ij}g)(x)=\int k_{ij}(x,y)g(y)\,d\mu_j(y).
\]
These densities are positive, continuous and bounded at each finite regulator. Each skin separates its two sides by the anchor range of a plaquette. Thus for \(i<j<l\),
\[
             k_{il}(x,z)=\int k_{ij}(x,y)k_{jl}(y,z)\,d\mu_j(y). \tag{1}
\]
Both margins of each kernel integrate to one. For example with raw three-skin density \(a(x)U(x,y)V(y,z)c(z)/Z\) relative to the three product Haar references, put \(u(y)=\int aU,\ v(y)=\int Vc\), integrating the indicated end. Then the middle density is \(uv/Z\). The two factors \(1/v\) and \(1/u\) in the conditional densities of z and x given y cancel against this **same** density in (1). Every weight internal to y must be allocated just once. Restarting either message with free boundary can change (1).

There is also an exact projection at each skin. Let \(P_i\) denote averaging over the site gauges on its vertices. This is an orthogonal projection on \(L^2(\mu_i)\). Every site action on a skin extends to the full field. The joint law is invariant under the simultaneous actions, so
\[
                    P_i K_{ij}=K_{ij}P_j .
\]
Here one may average over the full lattice gauge group on both sides, including when adjacent skins share vertices. Write \(K^\circ_{ij}=P_i K_{ij}P_j\). These operators still compose by (1), and their kernels are the separate orbit averages of \(k_{ij}\). Equivalently use the orbit marginals at every step. The separate average at a shared vertex projects the operator. It does not give two independent gauges of the raw joint law.

Fix \(0\le i\le\lfloor s/4\rfloor,\ \lceil3s/4\rceil\le l\le s\). The two end vertex sets are disjoint, hence \(K_{il}=K^\circ_{il}\) by independent gauge actions. For **any** partition \(i=i_0<\cdots<i_d=l\),
\[
        K_{il}=K^\circ_{i_0 i_1}\cdots K^\circ_{i_{d-1}i_d}.        \tag{2}
\]
In particular the projected middle functions are evaluated on the same skin, with all deterministic identities between its two path lists. This holds before taking a thermodynamic limit. No frame-dependent label has been conditioned on.

### 2. A retained product and two ordered copies

Write \(r=k_{il}\). With \(x,y,y'\) independent under \(\mu_i,\mu_l,\mu_l\), define
\[
 G=E_0 F(r(x,y),r(x,y')),\qquad
 F(a,b)=\frac{(a-b)^2}{2(a+b)},\quad F(0,0)=0 .                    \tag{3}
\]
This is SEED12 (3). Choose nonnegative kernels \(B_j\) dominated pointwise by the respective factors of (2), indexed by \(1\le j\le d\). For calculations entirely on orbit spaces take the subkernels separately invariant as in §5. The inequalities also allow frame-dependent deletions on the full marginal spaces. All operator products use their original middle measures. Let \(B=B_1\cdots B_d\) have kernel b. Write
\[
       M=E_0 b,\qquad U=E_0 b^2,\qquad
       \delta=1-M,\qquad \mathcal W=\|\wedge^2 B\|_{\rm HS}^2 .
\]
Thus \(0\le b\le r\). The mass lost equals the sum over j of
\(\langle 1,B_1\cdots B_{j-1}(K^\circ_{i_{j-1} i_j}-B_j)1\rangle\)
by telescoping. This uses the surviving measure, and is bounded by the sum of losses at the original marginals. We do not normalize after deletion.

If \(M>0\), then
\[
 \boxed{G\ \le\ 1-\frac{M^3}{U}\
 \le\ 1-\frac{M^3}{1+\mathcal W/M^2}\
 \le\ 3\delta+M\mathcal W.}                                      \tag{4}
\]
For zero mass use \(G\le1\). Indeed \(1-G=E_0\,2rr'/(r+r')\), and the harmonic mean increases in each argument. Replacing r by b, write \(m(x)=\int b(x,y)\,d\mu_l\), \(L(x)=\int b(x,y)^2\,d\mu_l\). Cauchy–Schwarz on the two independent y slots gives
\[
 E_0[2bb'/(b+b')\mid x]\ \ge\
 \frac{(E_0[bb'\mid x])^2}{E_0[bb'(b+b')/2\mid x]}=\frac{m^3}{L}.
\]
Read zero on zero rows. A second application gives \(E[m^3/L]\ge(E[m^{3/2}])^2/U\ge M^3/U\). Domination by a conditional probability operator gives \(\|B\|_{\rm op}\le1\) by Jensen, and testing constants gives \(\|B\|_{\rm op}\ge M\). If its singular values are \(\sigma_1\ge\sigma_2\ge\cdots\), then
\(\mathcal W=\sum_{p<q}\sigma_p^2\sigma_q^2\ge M^2(U-\sigma_1^2)\).
This proves the second bound. Use \(1-M^3\le3\delta\) and \(1-1/(1+z)\le z\) for the last.

On ordered tuples \(X=(x_1,x_2),Y=(y_1,y_2)\) with product marginals, put \(D_b(X,Y)=\det[b(x_p,y_q)]_{p,q=1,2}\). Then
\[
 \mathcal W=\tfrac14\int D_b^2,\qquad
 D_b(X,Y)=2^{1-d}\int\prod_{j=1}^d D_{b_j}(Z_{j-1},Z_j)
                         \prod_{j=1}^{d-1}d\mu_{i_j}^{\otimes2}(Z_j),
 \quad Z_0=X,\quad Z_d=Y .                                       \tag{5}
\]
The kernel on the antisymmetric subspace extended by zero is \(D_b/2\). Expanding two determinants and exchanging the two middle variables gives the factor two per composition. Applying the operator to the normalized antisymmetric products of singular vectors gives the listed singular products. Thus (5) squares a signed integral. Bounds that see just the size of a local orientation or advance may lose these cancellations.

### 3. An endpoint test robust to rare matches

Write \(\|\cdot\|_2\) for the kernel norm under the **independent** end marginals, and use 1 also for the constant kernel. For every nonnegative square-integrable end function H,
\[
 \boxed{G\ \le\ \delta+E_0 H+\|b-1-H\|_2^2.}                       \tag{6}
\]
H need not be a retained subkernel. The minimum of the last two terms is \(E_0\phi(b)\), where
\[
 H_*(b)=(b-3/2)_+,\qquad
 \phi(t)=
 \begin{cases}
 (t-1)^2,&0\le t\le3/2,\\
 t-5/4,&t\ge3/2.
 \end{cases}
\]
In particular no products are required to be small on a rare set of coherently matched ends. There is a converse up to constants,
\[
       G\le\delta+E_0\phi(b)\le\frac{81}{16}G+3\delta.              \tag{7}
\]

For the proof the first bound of (4) applies to any measurable \(0\le c\le r\), irrespective of whether it factors at the intermediate skins. With \(m_0=E_0 c,\ u_0=E_0 c^2\) it gives
\[
 G\le 2-3m_0+u_0=1-m_0+E_0(c-1)^2 .
\]
Indeed \(u_0+m_0^3/u_0\ge2m_0^{3/2}\ge3m_0-1\), with the null case direct. Take \(c=\min(b,3/2)\). Completing the scalar square over \(H\ge0\) proves (6). The derivative of \(\phi\) lies between \(-2\) and 1. Hence \(E_0\phi(b)\le E_0\phi(r)+2\delta\). Jensen in the independent \(y'\) slot of (3) gives \(E_0 F(r,1)\le G\). For \(t\le3/2\), \(\phi(t)=2(t+1)F(t,1)\). Above that point the ratio is \(2+7/(2z)-1/z^2\) with \(z=t-1\), at most \(81/16\) by completing a square in \(1/z\). This proves (7). The constants need no inverse lower bound on a conditional density.

### 4. What to contract at the same skin

At any split \(B=AC\), let the right singular vectors of A be \(u_p\) with singular values \(a_p\), and the left singular vectors of C be \(v_q\) with singular values \(c_q\). At the shared skin k,
\[
 U=\sum_{p,q} a_p^2 c_q^2
       |\langle u_p,v_q\rangle_{\mu_k}|^2.                        \tag{8}
\]
This follows by evaluating the product between the outer singular vectors. For \(H=\sum_{n=1}^h f_n(x)g_n(y)\) real and nonnegative in total, the right side of (6) is
\[
 \delta+E_0H+U+\|1+H\|_2^2
       -2M-2\sum_n\langle A^*f_n,Cg_n\rangle_{\mu_k}.             \tag{9}
\]
Thus end tests can be priced by the **same** middle measurement. If one groups the ends into finite cells, the best cell-constant H is
\((E_0[b\mid\text{two cells}]-3/2)_+\)
by the conditional quadratic minimization. The norm U still sees within-cell variation. The approximation to the optimum of (6) converges on increasing generating product partitions by \(L^2\) convergence and the Lipschitz positive part. This does not give a uniform rank requirement.

For example, in (8) with \(B=K_{il}\), the constant contributes exactly 1. On the centered spaces, arrange the remaining \(a_p,c_q\) in decreasing order starting at 1. For a rectangle \(p\le P,\ q\le Q\) of those terms, the omitted sum is at most
\[
      a_{P+1}^2\sum_q c_q^2+c_{Q+1}^2\sum_{p\le P}a_p^2.          \tag{10}
\]
Apply Bessel's inequality first to all omitted p and then to the remaining omitted q. The same bound works for general B when counting **all** singular values, without removing a constant. Both terms in (10) need actual norm bounds. Replacing each overlap by one discards useful information even in a three-skin example. If the middle holds two independent fair bits and each end reads a distinct bit with independent flip probability \(0<e<1/2\), both centered singular norms are \(1-2e\) but their overlap vanishes. Reading the same bit at the other end restores overlap one with no change in the two spectra.

### 5. Finite rank with a relative Wilson error

Subdivide into single steps. Across the step at \(D_j\) write \(m=s+2j,\ n_j=24m^3-6m^2\) for the face count of SEED39 (5). The raw density in (1) for this step is
\[
 k_{j,j+1}(x,y)=l_j(x)\,r_j(y)\exp[-2\beta n_j+z_j(x,y)],
 \qquad
 z_j=\beta\sum_{f=1}^{n_j}(1+a_f(x)\cdot b_f(y)).                  \tag{11}
\]
Here the paths are those of SEED38. Integrating the two open sides and dividing by the actual two skin densities gives positive \(l_j,r_j\) individually invariant under the site gauges. This follows by changing variables on the respective sides, including at shared vertices. Equation (11) includes the ordinary end factors even if the same skin is used on the next step.

Replace \(\exp z_j\) by its Taylor sum through total degree \(d_j\) and apply the two orbit projections to the resulting kernel. Denote this subkernel by \(B^{(j)}\). With
\[
 0<\eta_j<1,\qquad
 d_j=\left\lceil2(\exp(1)-1)\beta n_j+\log(1/\eta_j)\right\rceil ,
\]
we have pointwise
\[
 (1-\eta_j)K^\circ_{j,j+1}\le B^{(j)}\le K^\circ_{j,j+1},
 \qquad
 \operatorname{rank} B^{(j)}
     \le {d_j+4t_j\choose 4t_j},\qquad
 t_j=16m^3-48m^2+48m-15 .                                       \tag{12}
\]
Indeed the omitted relative part is a Poisson tail with mean \(z_j\le2\beta n_j\), bounded by \(\exp[(\exp(1)-1)z_j-d_j]\) by exponential Markov. Projection preserves the inequalities. This uses the **sum** over the faces. The polynomial expansion can have signed separated terms even though the truncated kernel is positive.

To see the rank, first expand into inside monomials of degree at most \(d_j\) in the real path coordinates, times \(l_j\), with all other factors outside. After averaging the inside gauges, evaluate the invariant functions on the representative of SEED39 §4. Fix the outgoing leaves of the upper facets, then the tangential tree in the projected boundary graph. Each inside path is now identity, a remaining tangential link, or its inverse, including duplicates. Even the subsequent gauge average at this representative uses fixed left and right rotations of these arguments, linear in quaternion coordinates. Inversion is real linear too. Thus only polynomials in \(4t_j\) real coordinates of degree at most \(d_j\) are needed, all multiplied by the same \(l_j\). This argument uses a spanning set, regardless of algebraic dependencies or simultaneous root conjugation. Projection on the outside cannot increase rank.

The product of the \(B^{(j)}\) across any subinterval is bounded below by the true projected kernel times \(\prod(1-\eta_j)\). In particular \(\delta\le\sum_j\eta_j\) over the full interval. There is no factor exponential in its area multiplying this mass error. For a separated expansion \(B^{(j)}(x,y)=\sum_\alpha f_{j\alpha}(x)g_{j\alpha}(y)\), every pair of successive factors contracts by the matrix
\[
       \int g_{j\alpha}(y)\,f_{j+1,\nu}(y)\,d\mu_{j+1}(y).          \tag{13}
\]
The end Grams and the linear moments in (9) complete finite matrix formulas. The ranks can be enormous and the integrals include true Wilson normalizers. Equation (12) bounds the analytic truncation only. Any approximation of the entries needs its own error budget. SEED37 provides an alternative finite cubature for the original scalar G and does not automatically give those entry errors.

### 6. Required size

As one possible allocation, take \(\eta_j=10^{-6}/(l-i)\). It then suffices to prove for the prescribed product and one nonnegative H that
\[
           E_0 H+\|b-1-H\|_2^2\ \le\ 12\cdot10^{-6}.              \tag{14}
\]
Indeed (6) gives \(G\le13\cdot10^{-6}<2\epsilon-\epsilon^2\), \(\epsilon=1/150000\), so SEED4 (2)–(3) apply to the empty mask. Alternatively one can test (4) directly. The kernels keep all normalizations of the original torus. The scaling required is \(s=\lceil L_{\rm phys}/a_{\rm mesh}\rceil\) at a fixed physical length with the issued coupling and spacing, first through the cutoff at each fixed outer index and then along the same outer returns. The displayed tests would suffice with the corresponding ordered upper limits and the indicated slack.

## Not done / not checked

**GAP:** The middle contractions in (8)–(9) have no proved bound of the required size on the running family. Gauge projection and finite rank alone leave that problem. There is no estimate on the remaining masks or continuum gap here.

## Resume here

Test whether the rare matches removable by (6) can instead be removed inexpensively by independent retention decisions on the successive annuli. A common latent set can make an end coincidence rare even though each single choice remains typical of its neighboring middle state.
