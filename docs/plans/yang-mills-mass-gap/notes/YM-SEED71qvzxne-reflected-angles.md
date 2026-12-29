# YM-SEED71qvzxne. A reflected pair of local readings bounds the constant plaquette

## Result

Use ordinary periodic fundamental SU(2) Wilson probability on \((2D)^4\), unit quaternions, product probability Haar and elementary price \(1-\operatorname{Re}U_f\) with weight \(e^{-t(1-\operatorname{Re}U_f)}\). Put
\[
        L=\log t,\qquad\lambda=t^{-1/2},\qquad
                    c\sqrt t\le D\le t^{a_*}                        \tag{1}
\]
for an integer D and a fixed finite \(a_*\). All \(O_L\) bounds allow a fixed power of L. Constants are fixed before taking large t.

Assume that with probability at least \(1-\varepsilon\) the field has a representation after wrapping signs of the form
\[
 \begin{split}
 U^\sigma_{x,j}&=g_x e^{v_{x,j}} A_j g_{x+j}^{-1},\qquad
 |A_j-1|\le c_1/D,\qquad v=d_1^* B,\\
 \|v\|_\infty+\|B\|_\infty&\le C L^C\lambda,\qquad
  D^2\chi(A)\le C t^{-\delta},\qquad
 \chi(A)=\max_{i\ne j}|A_i A_j-A_j A_i| .
 \end{split}                                                       \tag{2}
\]
Here \(\delta>0\) is fixed, \(g_x,A_j\) are unit quaternions, and the face and link arrays \(B,v\) take imaginary quaternion values. The wrapping signs are products of the usual center cuts. No straight-run estimate is assumed.

We propose that outside a set of probability at most \(C'\varepsilon\), there is a representation (2) and **every** such representation satisfies
\[
                     \boxed{\ D^2\chi(A)\lesssim_L\lambda.\ }       \tag{3}
\]
In particular the constant action satisfies \(t S_A(0)\lesssim_L1\) there, since \(S_A(0)=(2D)^4\sum_{i<j}|A_i A_j-A_j A_i|^2/2\). The probability bound preserves the failure exponent up to a fixed factor.

## Labels and dependencies

**Conjectured**, conditional on **Source-claim** SEED71qvzxnb §§1–4. We specify how its deterministic estimates extend over (1). The probabilistic input is (2) on the original Wilson torus. In the sharp-chart range \(D\asymp t^\alpha,\ 1/2<\alpha<1\), sufficient inputs are the original coverage and chart bounds listed in SEED71qvzxnb §5. For larger D the required placement, potential and preliminary commutator bound remain separate hypotheses.

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git ls-tree -r --name-only 3a9a93fca "$N" | grep -E '/YM-SEED71qvzx(mft|nb|ml)-'
~~~

### 1. A local reading in a half of the torus

Fix ordered axes \(i\ne j\). Write \(o=0\). Condition on **all** links tangent to the two site planes at \(x_i=0,D\). The open halves, including their normal links touching either plane, are then independent and identically distributed after reflecting the negative half by \(x_i\mapsto -x_i\). Indeed each plaquette lies on a plane or in just one closed half and uses only its own free links and the fixed boundary links. The actions agree under reflection and link inversion by the real trace, and the product Haar reference also agrees. The reflection fixes the conditioned links pointwise.

In the positive coordinates on each of the two copies take the same closed cube Q, with i-coordinate in \([0,D]\) and all other coordinates in \([-\lfloor D/2\rfloor,D-\lfloor D/2\rfloor]\). Its vertices are distinct on the torus. The point o lies on its lower face. Let
\[
              P_{ij}(A)=A_i A_j A_i^{-1}A_j^{-1}.
\]
At this cube choose a local witness \(h,v',B',C_j\) for the **raw** links by the following deterministic rule. Require
\[
  |h_x^{-1}U_{x,j}h_{x+j}-e^{v'_{x,j}} C_j|
           \le C_2 L^{C_2}\lambda/D
\]
on all cube links, (2)'s constant, commutator and maximum bounds for the primed data, and \(v'=d_1^* B'\) on the interior links. Use all orientations of the face cochain with the usual signs, so the last equation only needs the faces of the cube. Choose the tolerance \(C_2\) large enough for the reflection below. If no witness exists output zero. Otherwise select one witness by the **same Borel rule** on each copy and output
\[
                      Z=\operatorname{Ad}(h_o)\operatorname{Im}P_{ij}(C)
                                    \ \in\mathbb R^3 .             \tag{4}
\]
All sets of witnesses are compact with closed graph. For example take successive finite closed covers of the compact witness space with diameters tending to zero, retaining at each stage the first member whose intersection with the previous retained sets and the fiber is nonempty. The finite-intersection existence tests are compact projections. The nested intersections select a Borel limit. No covariance of this rule under gauge rotations is necessary, since the two copies use literally the same conditioned boundary.

For **each** global representation (2), the positive cube has its exact restriction as an allowed witness after absorbing the wrapping signs into site gauges. This is possible since the signs have unit elementary holonomy on a contractible cube. The negative cube pulled back by reflection also has an allowed witness. The new constants are \(A_i^{-1}\) and unchanged \(A_l\) for \(l\ne i\). The face and link arrays are pulled back as oriented cochains, so \(v'=d_1^* B'\) is preserved on interior links. The reversed occurrence of a link e in direction i gives
\[
       (e^{v_e}A_i)^{-1}
            =e^{-\operatorname{Ad}(A_i^{-1})v_e} A_i^{-1}
            =e^{-v_e} A_i^{-1}+O_L(\lambda/D),
\]
using the shifted base of the reversed link. Thus one can keep the exact pulled-back cochain \(-v_e\) and charge the chord tolerance. All commutator sizes are unchanged by replacing one argument by its inverse. At o both raw gauges obtained from g equal \(g_o\) up to a central sign, hence act identically by conjugation. The two selected witnesses can be unrelated to these restrictions.

### 2. Transferring the interior comparison back to the plane

Fix a small constant \(c_2\in(0,1/8)\), to be chosen using only the angular cap, and \(p=\lfloor c_2D\rfloor e_i\). Compare any two local witnesses on the same Q. Call them \(g,A\) and \(h,C\), suppressing the remaining arrays. Take the common ordered angular peels of SEED71qvzxnb at origin **p**, writing them \(Q_x^A,Q_x^C\), and put
\[
       S_x=g_x^{-1}h_x,\qquad k_x=Q_x^A S_x (Q_x^C)^{-1}.
\]
These gauges satisfy SEED71qvzxnb (5) with its indicated tolerances. On a box centered at p of sides comparable to \(c_2D\), its (10) gives
\[
         |P_{ij}(A)-S_p P_{ij}(C) S_p^{-1}|
                                      \lesssim_L\lambda/D^2 .      \tag{5}
\]
Indeed \(Q_p^A=Q_p^C=1\). For clarity, the deterministic argument there uses \(D\chi=O(1/D)=O(\lambda)\), bounded scaled angular frequencies, and enough nested buffers to absorb repeated products with \(\lambda+D^2\chi\). Throughout (1) take a fixed number n with \(n\min(1/2,\delta)>a_*\) and one extra buffer. That proof's (8)–(9) then give the same bound \(\|d_0 k\|_\infty\lesssim_L\lambda/D\), followed by its (10). The preliminary two iterations using \(\lambda^2D\le C\) in the weaker assertion there are unnecessary. Start the stronger iteration directly at \(\|d_0 k\|_\infty\lesssim_L\lambda\), which follows from the link equation. Constants may depend on the fixed \(c_2\).

We need only \(o(1)\) variation of k between p and o. Keep the **same peels at p** on the whole cube. For every dyadic H along the descent to the plane, take boxes of sides comparable with H, at distances comparable with H from the plane and inside Q. On any such box the first equation of SEED71qvzxnb (6) still gives
\[
          d_0 k=d_1^* T+E,\quad
   \|T\|_\infty\lesssim_L\lambda,\quad
   \|E\|_\infty\lesssim_L D\chi_*+\lambda/D+\lambda X ,
\]
where \(\chi_*=\max(\chi(A),\chi(C))\) and X is the maximum gradient in the larger box. Here the angular residuals retain the global bound \(O(D\chi_*)\). Apply the local cutoff estimate SEED71qvzxnb (4) with size H. Through fixed nested buffers this gives
\[
              \|d_0 k\|_{\rm inner,\infty}
                         \lesssim_L \lambda/H+D\chi_* .             \tag{6}
\]
Indeed each iteration costs \(O_L(\lambda)\) on the preceding X. Use more than \(2a_*\) iterations, starting at \(O_L(\lambda)\), since \(H\le D\le t^{a_*}\). For H bounded by the fixed buffer threshold the original link estimate suffices.

For example, partition the steps of the line from o to p by height intervals \([H,2H)\) with H a power of two, shortening the last interval at p. Each such segment can be covered by a fixed number of inner boxes of radius \(H/16\) with outer boxes of radius \(H/4\), rounding for large H. All fit inside Q. The bounded initial segment including the edge out of o uses the direct link bound. Summing (6) gives
\[
       |k_p-k_o|\lesssim_L\lambda+D^2\chi_*=o(1),\qquad
                  |S_p-S_o|\le 2c_1 c_2+o(1).                     \tag{7}
\]
The second assertion uses only the i powers in the two peels at o, each of distance at most \(c_1 c_2\) from one. The logarithmic factors from the first assertion do not multiply this last angular price.

Consequently there is a threshold \(a_D=C_3L^{C_3}\lambda/D^2\) such that the two readings in boundary frames satisfy
\[
  \left|\operatorname{Ad}(h_o)\operatorname{Im}P_{ij}(C)
          -\operatorname{Ad}(g_o)\operatorname{Im}P_{ij}(A)\right|
     \le a_D+(4c_1 c_2+o(1))|\operatorname{Im}P_{ij}(A)|.            \tag{8}
\]
To see the relative factor on the A side, first write (5) in the form comparing \(\operatorname{Im}P_{ij}(C)\) to the conjugate of \(\operatorname{Im}P_{ij}(A)\) by \(S_p^{-1}\). Replacing \(S_p^{-1}\) by \(S_o^{-1}\) costs at most twice their chord times the length of the latter imaginary vector. Then apply \(\operatorname{Ad}(h_o)\). This argument never extends the sharp interior estimate to the plane itself.

### 3. Conditional collision of the readings

Apply (8) on each side, using as the first witness the corresponding restriction of a common global representation. Write
\[
               v_*=\operatorname{Ad}(g_o)\operatorname{Im}P_{ij}(A)
\]
for its positive reading. In the reflected copy the constant plaquette equals
\[
             A_i^{-1}\,P_{ij}(A)^{-1}\,A_i .
\]
Its imaginary part in the same boundary frame is \(-v_*+O(|v_*|/D)\), by the angular cap. The two plane site signs disappear under conjugation. Choose \(c_2\) sufficiently small, then t large, so that the two selected readings of (4) satisfy
\[
             |Z^+-v_*|\le a_D+|v_*|/20,\qquad
             |Z^-+v_*|\le a_D+|v_*|/20 .                          \tag{9}
\]
All constants are uniform over the allowed witnesses at this t. This concerns two readings of the same original field, and does not condition either half on success of the global representation.

Partition the unit sphere into a fixed finite number J of Borel cells with chord diameters at most one. Record a nonempty label l only for polar directions of readings of length greater than \(10a_D\), and otherwise return a null label. On the original success event the two labels cannot agree at a nonempty value. Indeed if even one length exceeds the threshold, (9) implies \(|v_*|\ge 8a_D\). Each unit direction is then within \(2(1/8+1/20)\) of its corresponding opposite unit target. Their mutual chord is greater than one.

Denote the two plane pinning by \(\mathcal P\) and let \(p_l(\mathcal P)\) be the conditional probability of nonempty label l for one copy. Conditional independence and identical laws from §1 imply
\[
  \varepsilon
       \ \ge\ \sum_{l=1}^J E\,p_l(\mathcal P)^2
       \ \ge\ J^{-1} E\left(\sum_{l=1}^J p_l(\mathcal P)\right)^2
       = J^{-1}\Pr\{|Z^+|>10a_D,\ |Z^-|>10a_D\}.                   \tag{10}
\]
This is a bound using the true boundary mixture. No lower estimate uniform over boundary values is required.

For large t, \(|\operatorname{Im}P_{ij}(A)|\ge \tfrac12|P_{ij}(A)-1|\), uniformly by the cap. Therefore if on success any allowed global representation has \(|A_iA_j-A_jA_i|>30a_D\), (9) implies **both** \(|Z^+|>10a_D\) and \(|Z^-|>10a_D\). Sum (10) over the six pairs, taking the first listed direction as the reflected one, then add the original failure probability. The resulting exceptional probability at most \((1+6J)\varepsilon\) proves (3), including its assertion for all allowed witnesses.

## Checks and scope

Both the deterministic comparison and the reading use a single common origin on the boundary for final colors. The two peeled frames are compared first at an interior point. The descent to the boundary only compares relative gauges and uses no unweighted line-length estimate. Full half-period site planes are used for the conditional identical law. The probability estimate in (10) uses both readings above the threshold to avoid a square-root loss. The result does not on its own furnish the preliminary representation (2) on a larger geometry, a count of eigenvalues there, or a continuum gap. No measurement or formal replay was used.
