# YM-SEED57. Signed strip cancellation and projection of a constant face field

## Result

Use the perpendicular quadratic Q from SEED54c (6), with the explicit expansion of SEED55b §2. Write \(\delta=\beta^{-1/2}\). With i,j,n an oriented orthonormal color basis, truncate the incidence bases to \(1+|x|_\infty\le K\), where \(K\ge C R\) is inside the uncut part of the potentials. On the lift the resulting quadratic is
\[
                 Q_0=\delta F_i^{\mathsf T} B_K F_j ,
                 \qquad B_K^{\mathsf T}=-B_K .                     \tag{1}
\]
Here \(F_i\) is the column of scaled framed face components. The matrix B without subscript uses the infinite uncut potentials. It is deterministic. For a six-vector u let Su be the field with that same value in each orientation at every site. For unit u and v I obtain
\[
 \begin{split}
 (Su)^{\mathsf T} B Sv&=0,\qquad
             |(Su)^{\mathsf T} B_K Sv|\le C R^8/K^4,\\
  \|B Su\|_2^2&\le CR^6,\qquad
                \boxed{\|\Pi B Su\|_2^2\le C R^5},\\
  \|\Pi B_K Su\|_2^2&\le C(R^5+R^{16}/K^{10}) .                    \tag{2}
 \end{split}
\]
The projection \(\Pi=d_1d_1^*A_4^{-1}\) is the infinite-lattice orthogonal curl projection on faces. These are counting norms. The signed identity with two constant arguments does not hold for one arbitrary argument. The single-constant estimate uses the projection on the most concentrated coordinate plane.

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED51 and SEED53–55b. The PI suggested grouping the smooth errors by orientation before taking norms. Author-side readers checked strip counts and the two-constant cancellation. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED51-prediction SEED53-plane SEED54c-cosine SEED55b-sources
do
    git show d68aebd1a:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. Which matrix occurs

Work in coordinates \(0,1,2,3\), in that order in the signed coordinate paths of SEED51. Use its test cochain h supported on the spatial 12-faces at time zero, \(h_{12}=R^5 A_{\rm sp}^3\psi(x/R)\), with the same smooth bump. Define
\[
      g=(A_4^{-1}h)_{12},\quad v=d_1^* A_4^{-1}h,\qquad
                             w=d_2 A_4^{-1}h .
\]
The symbol v will now denote this edge potential. Each nonzero component of v or w is a signed first difference of g, possibly translated by one.

The following construction specifies B by incidence, without choosing a new gauge. Use \(F_n(d_1v)-Z_{v,n}\) for the action correction and \(\langle w,d_2F_n\rangle\) for the cube correction. Take the coefficient of \(\delta\) as in SEED53 (8)–(9), SEED55b (5)–(6), treating the F's as formal vector arguments in this coefficient. Every contribution is a cross product in color paired with n, giving the skew matrix in (1). More explicitly, each incidence is a fixed finite sum of the following types, with signs depending only on directions and positions in the face or cube.

* In the action the signed insertion is \((\operatorname{Ad}_P n)\cdot F(p)\), with P the face prefix to the tail, including the inverse when appropriate. The first correction pairs the linear imaginary prefix with \(F(p)\) by a cross product. The minus sign comes from subtracting the action score.
* In the cube, the signed difference of the two three-face products in SEED53 §3 is zero. Isolating \(d_2 F\) gives local pairs of face vectors and terms pairing a shifted face with the linear imaginary part of its one-link prefix. The route determines the signs. In either type at least one face is based within a bounded distance of the incidence base.

The coefficient outside a pair is a fixed constant times a component of v or w at that incidence, with at most fixed offsets. The other argument is either local or comes from one positive framed link in direction \(\mu\) at a nearby y, possibly with an overall inversion sign. Its linear imaginary term on a formal face field f is
\[
              -\sum_{\nu>\mu}\sum_{l=0}^{y_\nu-1}
                    f_{\mu\nu}(y_0,\ldots,y_{\nu-1},l,0,\ldots,0). \tag{3}
\]
Use the signed sum, so a negative end gives minus the sum from \(y_\nu\) to \(-1\). This follows by moving the appended \(\mu\)-step left through later runs. A negative step uses the canonical frame one vertex lower, as in SEED53. The formula also gives the negative of the reversed occurrence after using its positive tail. In particular the coefficient of a fixed strip is translation invariant at the **incidence base** apart from the signed strip itself and the translated v or w. There are no absolute run lengths inside (3).

### 2. Norms and affine moments

Write \(r_x=1+|x|_\infty\), and \(B_t^{\rm sh}\) for the part from a dyadic shell \(t\le r_x<2t\), allowing an additional restriction on its bases. Let \(E_t\) be the squared counting norm of v,w on that shell enlarged by the fixed incidence offsets. Then
\[
 E_t\le C\min(R^2,R^{16}t^{-14}),\quad
 \|B_t^{\rm sh}\|_{\rm HS}^2\le C t E_t,\quad
 \sum_p\left(\sum_q |(B_t^{\rm sh})_{pq}|\right)^2
                                         \le C t^4 E_t.            \tag{4}
\]
For the first estimate the total squared norm is \(\langle h,A_4^{-1}h\rangle\le CR^2\). Indeed the inverse kernel is bounded by \(C(1+|x|_\infty)^{-2}\) by the dyadic argument of SEED51 (2) with no numerator differences. Its sum over a spatial patch of radius \(CR\) is \(O(R)\) at each patch point. Use \(\|h\|_\infty\le C/R,\ \|h\|_1\le CR^2\). For large t use the inverse ninth-power estimates there.

Each incidence has \(O(t)\) terms with bounded multiplicity for a fixed ordered pair, since a local face fixes the incidence up to bounded choices and a strip never repeats a face. This gives the second estimate. For a fixed row face, local occurrences cost \(O(t)\) in multiplicity. As a strip face in (3) the multiplicity is \(O(t^{4-\nu})\), since coordinates before \(\nu\) are prescribed. Thus any row has at most \(Ct^3\) occurrences. Apply Cauchy–Schwarz on each row and sum the individual squared coefficients, of total at most \(CtE_t\). The same reasoning works on columns. Omitting strip terms with \(\nu=1\) improves \(t^4\) to \(t^3\).

Summing the norms over dyadic t gives
\[
 \begin{split}
  \|B_K\|_{\rm HS}^2&\le CR^3,\qquad
  \sum_p\Big(\sum_q |(B_K)_{pq}|\Big)^2\le CR^6,\\
  \sum_p\Big(\sum_q r_{x_q}|(B_K)_{pq}|\Big)^2&\le CR^8,\qquad
  \sum_{p,q}|(B_K)_{pq}|\,(1+r_{x_p}/R+r_{x_q}/R)\le CR^4 .       \tag{5}
 \end{split}
\]
The last bound uses the first two radial moments in SEED55b (7). The estimates also hold without truncation. The omitted part has entrywise first norm at most \(CR^8/K^4\), and its row first norms have counting second norm at most \(CR^8/K^5\), by (4). In particular all pairings with constant fields here are absolutely defined.

On fields constant by orientation (3) is linear in y. Each incidence with both arguments constant thus multiplies v or w by an affine polynomial of the anchor, including all shifts. The zeroth and first moments of v,w vanish. Indeed their Fourier transforms at zero are \(O_R(|k|^5)\) by the six differences in h, one further difference and the inverse Laplacian. Their first moments are absolutely summable by SEED51 (2). This proves the first line of (2) including the price of the omitted tail.

### 3. One constant input and the concentrated plane

Consider \(B Su\). The terms with a local output face have squared norm \(O(R^4)\) by the row proof of (4) with multiplicity \(Ct\). The strip outputs with \(\nu\ge2\) cost at most \(CR^5\) in squared norm by the improved count there. The only remaining strip is \(\mu=0,\nu=1\). It is supported on \(01\) faces at \((x_0,l,0,0)\). Before estimating it, retain all the signs of (3).

For a single incidence type with that strip, change variables from the incidence base to the positive strip-link tail y. The coefficient function \(c(y)\) is a constant times a translate of a first difference of g. Its strip output up to sign is the two-dimensional array
\[
 z(x_0,l)=\sum_{y_1}\bar c(x_0,y_1)\,s_l(y_1),
 \qquad \bar c(x_0,y_1)=\sum_{y_2,y_3}c(x_0,y_1,y_2,y_3),
\]
where \(s_l(y)\) is the coefficient of index l in the signed sum from 0 to \(y-1\). The unused coordinates are zero in the output. For every \(x_0\), \(\sum_{y_1}\bar c(x_0,y_1)=0\). To check this, the Fourier transform of c at spatial frequency zero vanishes, also at the origin by continuity. Thus
\[
     z(x_0,l-1)-z(x_0,l)=\bar c(x_0,l).                            \tag{6}
\]
Indeed \(s_{l-1}(y)-s_l(y)={\bf1}_{y=l}-{\bf1}_{l=0}\). This is where the signed length and the full source moment matter.

Write \(\lambda_j=4\sin^2(k_j/2)\), \(\lambda_{01}=\lambda_0+\lambda_1\). Use normalized Lebesgue measure on each frequency circle. The magnitude of the multiplier for a first difference surviving the transverse sum is bounded by \(\sqrt{\lambda_{01}}\). For every sufficiently large fixed J, (6) gives almost everywhere
\[
 |\widehat z(k_0,k_1)|^2
   \le C_J R^{16}(1+R|k_1|)^{-2J}
                           \frac{\lambda_1^5}{\lambda_{01}} .       \tag{7}
\]
In detail, the marginal of g has transform
\(R^5\lambda_1^3\widehat\psi_R(k_1,0,0)/\lambda_{01}\) away from zero. Use \(|\widehat\psi_R(k_1,0,0)|\le C_J R^3(1+R|k_1|)^{-J}\) by summation by parts, with \(|k_1|\le\pi\). Division by the difference in (6) costs \(1/\sqrt{\lambda_1}\). All these transforms are justified by absolute summability, using the inverse eighth-power tail for g by SEED51's dyadic argument.

For an input supported in face component 01 the squared norm of its curl projection has Fourier weight
\(\lambda_{01}/(\lambda_{01}+\lambda_2+\lambda_3)\). Indeed \(\Pi\) is an orthogonal projection and this is its diagonal entry by the exterior product symbol. The transform of the plane array is independent of the other two frequencies. Its projected squared norm is at most
\[
 C_J R^{16}\int
   \frac{\lambda_1^5(1+R|k_1|)^{-2J}}
        {\lambda_0+\lambda_1+\lambda_2+\lambda_3}\,dk
                    \le C R^{16}R^{-11}=C R^5 .                   \tag{8}
\]
For the last step integrate over \(k_0,k_2,k_3\) first. Even at \(k_1=0\) the reciprocal quadratic is integrable in those three dimensions. The remaining one-dimensional integral has the stated power. Only finitely many incidence types occur. This proves (2) by the triangle inequality and the squared tail estimate following (5).

### 4. The signed single-input estimate really uses the projection

For example take input u equal to the unit 02 component. In the 01 output on \((x_0,l,0,0)\), the action on a 02 face has a forward 2-edge with prefix the positive 0-link. Its coefficient is, up to a fixed overall sign, \(2v_2(y+e_0)\), with \(v_2\) the adjoint 1-difference of g. The 2-edge with inverse sign uses the prefix ending back at the positive tail. The two 0-links in this prefix have opposite signs and identical linear 01 strips, since the second is shifted only in coordinate 2, which is set to zero in (3). Thus the inverse 2-edge has no 01 strip contribution. The 0-edge variations have \(v_0=0\). In a cube a shifted face paired with the 0-link would have to be transverse to 0, so that term cannot use the 02 input. The terms with local output already have squared norm \(O(R^4)\).

Consequently the concentrated contribution is, up to an overall sign, twice the marginal of \(g(x_0+1,l,\cdot,\cdot)\) by (6) and the adjoint difference. Its unprojected squared norm is at least \(cR^6\) for large R. Use the transform in §3 on \(c_1/R\le |k_1|\le c_2/R,\ |k_0|\le c_1/R\) for fixed small \(0<c_1<c_2\). There \(|\widehat\psi_R(k_1,0,0)|\ge cR^3\) by the positive integral of the bump and uniform Riemann sums, so the marginal has magnitude at least \(cR^4\) on a set of measure \(c'R^{-2}\). This verifies the obstruction before projection. The projected estimate (8) is the quantity used for the Wilson score contraction.

## Not done / not checked

**GAP:** The matrix calculation treats deterministic common orientation values. It gives no smallness for the actual normalized interface without paying the fluctuating deviations, the score contractions and the interface complement.

## Resume here

Use the true action-score residual, with derivatives in a second color. Compare the resulting two-slot contraction to \(\Pi\) before estimating either surviving residual pair.
