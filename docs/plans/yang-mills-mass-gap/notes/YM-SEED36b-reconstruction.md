# YM-SEED36b. Reconstructing Wilson readings from arbitrarily clipped cells

## Result

On the ordinary finite periodic four-dimensional SU(2) Wilson law, let \(\mathcal U\) be any set of links with one cell index recorded for each. Use finite measurable partitions of the unit three-sphere with chord diameter bounds \(\delta_j\le1/100\). The other links can be left unchanged. There is a product randomization using only the recorded indices on \(\mathcal U\) that restores the entire field law within total variation
\[
           9000\cdot10^4\sqrt{19}\,
                  \left(\sum_{j\in\mathcal U}\beta^2\delta_j^4\right)^{1/2}.
                                                                    \tag{1}
\]
This is a comparison of distributions after forgetting the cell indices. The output need not remain in the input cell. No unrecorded link is used by the randomization on another link.

For the binary experiment G of SEED12, coarsen either or both disjoint link lists this way, keeping all originally early readings. Further labels of their respective full lists are allowed. With \(G_\circ\) the retained test,
\[
 \boxed{\displaystyle
       0\le G-G_\circ
            \le\min\left\{1,\ 3.2\cdot10^9
                  \left(\sum_{j\in\mathcal U}\beta^2\delta_j^4\right)^{1/2}
                   \right\}.}                                    \tag{2}
\]
The sum charges each original link once. For a common resolution with m links this only needs \(\beta\delta^2=o(m^{-1/2})\) for vanishing error. The constant is large. The proof does not require a full-score estimate, and the remaining test can still be hard.

## Labels

**Conjectured** pending independent review. **Source-claims** for the first-mask geometry and threshold of SEED4 and SEED12. Same-family collaborators checked the cap construction and the one-link square-root estimate. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED4-first-mask SEED12-infrared SEED32-dyadic SEED36-sign
do
    git show 46464a5e8:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. The needed kernel

Use probability Haar \(\lambda\) on the unit round \(S^3\) in \(\mathbb R^4\). Fix one partition, omit zero-mass cells, and write \(D=100\delta\le1\). We construct a nonnegative density \(K(x,z)\) depending on x only through its cell. It integrates to one in each argument with the other fixed. For \(r=|x-z|\) it has the estimates
\[
 \begin{split}
 &\left|\int (x-z)K(x,z)d\lambda(x)\right|\le7 D^2,\\
 &\int r^a K(x,z)d\lambda(x),\
     \int r^a K(x,z)d\lambda(z)\ \le (a+2)!\,D^a
                                       \qquad(a=2,4).              \tag{3}
 \end{split}
\]
The first line is a reverse conditional mean under Haar. It is this cancellation that allows a second-order error. Simply resampling uniformly inside each observed cell can have a reverse displacement of order \(\delta\).

Let \(B(x,z)=c_D e^{-|x-z|/D}\), normalized in either variable by rotation invariance. Under Haar the radial density at chord r is proportional to \(r^2\sqrt{1-r^2/4}\) on \([0,2]\), by polar coordinates. Thus the radial law under B is the gamma density proportional to \(r^2e^{-r/D}\) on the half-line tilted by a decreasing factor, extended by zero past 2. Its moment of order \(a\) is at most \((a+2)!D^a/2\) for integers \(a\ge0\), since an increasing and a decreasing function have nonpositive covariance. By symmetry and \(z\cdot(x-z)=-r^2/2\), its reverse mean displacement is at most \(6D^2\).

### 2. Correcting the cell averages

Number the cells \(E_i\), with masses \(p_i>0\), Haar conditional averages denoted by brackets \(\langle\cdot\rangle_i\), and centroids \(c_i=\langle x\rangle_i\). Choose \(q_i\) in each cell and put \(\Pi_i=I-q_i q_i^\top\). Define
\[
   B_i(z)=\langle B(x,z)\rangle_i,\qquad
   d_i(z)=\langle\Pi_i(x-c_i) B(x,z)\rangle_i.
\]
The vector \(d_i\) lies in the tangent plane at \(q_i\) and satisfies \(|d_i|\le\delta B_i\). Sample y uniformly in the chord cap of radius D around \(q_i\). Let \(\lambda_{ij}\) be the probability that y belongs to \(E_j\). Write
\[
 \bar c_i=\sum_j\lambda_{ij}c_j,\qquad
 a_{ij}=\Pi_i(c_j-\bar c_i),\qquad M_i=\sum_j\lambda_{ij}a_{ij}a_{ij}^\top .
\]
All inverses of \(M_i\) are on the three-dimensional tangent space.

Each unit tangent component of y has variance at least
\((3/4)^{3/2}D^2/5\). Indeed conditional on radius r the tangent variance is \(r^2(1-r^2/4)/3\). Bound the radial weight factor in the numerator below by \(\sqrt{3/4}\) and in the denominator above by one. Replacing y by the centroid of its cell loses at most \(\delta\) in standard deviation by the triangle inequality for centered variables. Thus \(M_i\succeq D^2 I/9\) on the tangent space. Also \(|a_{ij}|\le D+2\delta\) when \(\lambda_{ij}>0\), since the cap has zero tangential mean and the replaced point moves by at most \(\delta\).

Define
\[
 K_j(z)=B_j(z)+
      \sum_i\frac{p_i}{p_j}\lambda_{ij}\,
                     a_{ij}^{\top}M_i^{-1}d_i(z),\qquad
 K(x,z)=K_j(z)\quad(x\in E_j).                                    \tag{4}
\]
Since \(\int d_i(z)d\lambda(z)=0\), each row has mass one. Since \(\sum_j\lambda_{ij}a_{ij}=0\), the column identity \(\sum_j p_j K_j(z)=1\) holds exactly.

For fixed j, \(\sum_i p_i\lambda_{ij}/p_j\le1.01^3\). In fact at each \(y\in E_j\) the cells i whose cap contains y are contained in the cap of radius \(D+\delta\) around y. Integrate over y and divide by \(p_j\) and by the original cap volume. The volume ratio is at most \((1+\delta/D)^3\) from the decreasing radial factor. When \(\lambda_{ij}>0\), any points of the two cells are at distance at most \(D+2\delta\), hence \(B_i(z)\le e^{1.02}B_j(z)<3 B_j(z)\). The absolute value of the correction in (4) is at most
\[
           1.01^3\cdot 3\cdot1.02D\cdot9D^{-2}\delta B_j(z)
                                   <0.30 B_j(z).
\]
This proves positivity, and \(K(x,z)\le1.30e^{0.01}B(x,z)<2B(x,z)\) gives both moment estimates of (3).

Finally replacing x by centroids in \(\int x B(x,z)d\lambda(x)\) loses the weighted sum with weights \(p_i\) of
\(\langle(x-c_i)B(x,z)\rangle_i\).
For each i the correction in the output mean adds the same weight times
\[
                     \sum_j \lambda_{ij} c_j a_{ij}^\top M_i^{-1}d_i.
\]
Its projection by \(\Pi_i\) is precisely \(d_i\) by the covariance identity. The missing radial component of the original loss has magnitude at most \(\delta^2 B_i/2\), since \(q_i\cdot x=1-|x-q_i|^2/2\). For the added term subtract 1 from \(q_i\cdot c_j\) by centering. Its absolute radial component is then at most
\[
 \frac{(D+\delta)^2}{2}\sqrt{d_i^\top M_i^{-1}d_i}
       \le \frac{3(D+\delta)^2}{2D}\delta B_i.
\]
Here every point of a contributing j cell lies within \(D+\delta\) of \(q_i\). Sum using \(\sum_i p_i B_i=1\), and add the original \(6D^2\) bound. This proves (3) with room to spare.

### 3. Uniform one-link estimate

For densities p,q write \(H(p,q)=\|\sqrt p-\sqrt q\|_2\) with no factor \(1/\sqrt2\). With \(p(x)\propto\exp(h\cdot x)\), put \(t=|h|,\ g_y=\Pi_y h\), using tangent projection at y. The reconstructed density is \(Kp(z)=\int K(x,z)p(x)d\lambda(x)\). We prove
\[
                         H(Kp,p)\le1500\,t D^2.                   \tag{5}
\]
Integration by parts on the sphere, using \(\Delta(h\cdot y)=-3h\cdot y\) and \(\nabla^2(h\cdot y)=-(h\cdot y)I\), gives
\[
 E_p|g|^2=3E_p(h\cdot y)\le3t,\qquad
 E_p|g|^4=5E_p[(h\cdot y)|g|^2]\le15t^2.
\]
For the second identity integrate the divergence of \(p|g|^2g\).

At fixed z use the reverse Haar kernel \(K(x,z)d\lambda(x)\), writing its expectation as \(E_z^0\). Let \(u=h\cdot(x-z)\), \(R(u)=e^u-1-u\). Decompose
\[
 \frac{Kp(z)}{p(z)}-1=A(z)+B_*(z),\quad
 A=E_z^0[u+R(u)\mathbf1_{|u|\le1}],\quad
 B_*=E_z^0[R(u)\mathbf1_{|u|>1}]\ge0 .
\]
At either endpoint \(y=x,z\), \(|u|\le|g_y|r+t r^2/2\). For \(|u|\le1\) we have \(R(u)\le2u^2\) and \(u^2\le2(|g_z|^2+t)r^2\) by splitting at \(tr^2=1\). The signed first moment in (3) therefore gives
\[
 |A(z)|\le 103(|g_z|^2+t)D^2,\qquad E_p A^2\le103^2\cdot22\,t^2D^4 .
\]
For \(|u|>1\) both 1 and \(|u|\) are bounded by \(16(|g_y|^4+t^2)r^4\) at either endpoint. Indeed either \(|g_y|r\ge |u|/2\) or \(tr^2\ge|u|\). Bound \(R(u)\le e^u+|u|\) here. Charge the exponential term using \(p(z)e^u=p(x)\), applying the bound on 1 at x. Charge the other term at z. Both fourth moment estimates in (3) now give
\[
                         E_p B_*\le 2\cdot16\cdot720\cdot16\,t^2D^4 .
\]
For \(a+b\ge-1,\ b\ge0\),
\((\sqrt{1+a+b}-1)^2\le\min\{(a+b)^2,|a+b|\}\le2a^2+2b\).
For the last inequality use the square if \(b\le1\) and the absolute value otherwise. Integrating proves (5). In particular no exponential moment of a displacement at scale \(tD\) is required.

### 4. Restoring the Wilson field and the binary experiment

Take the unselected Wilson torus of SEED12 §1, with density proportional to \(\exp(-\beta\sum_f(1-\operatorname{Re}U_f))\) in unit quaternion notation. Each link is in six faces with three other links apiece. Color the graph of co-occurrence in a face on \(\mathcal U\) greedily with at most 19 colors. Given all other links, one color has independent one-link laws as in (5) with \(t_j\le6\beta\). This follows from the linearity of the face in each quaternion link including inverse occurrences. It holds for all exterior values.

Apply the product of (4) on a color a, leaving the other links fixed. Squared H for product probabilities is bounded by the sum of individual squares, by multiplication of affinities. Average over the unchanged exterior distribution. Writing \(\mathbb P\) for the full field law and \(K_a\) for this operation, we get
\[
 H(K_a\mathbb P,\mathbb P)\le
       9000\left(\sum_{j\in a}\beta^2 D_j^4\right)^{1/2}.
\]
Here \(D_j=100\delta_j\) is a length for link j. By telescoping the product of the color kernels, using H contraction on a common subsequent channel, the total distance is at most the sum of these bounds. For example
\(H(K_2K_1\mathbb P,\mathbb P)\le H(K_1\mathbb P,\mathbb P)+H(K_2\mathbb P,\mathbb P)\).
Thus every single-color estimate uses the original Wilson law. Cauchy over the colors proves (1), in fact for H, since total variation is at most H.

For G draw two independent Wilson fields and the fair sign as in SEED36. Apply the randomization separately on both fields and use the selected first reading and both second readings. This is possible from the coarse experiment alone. The first and second lists are disjoint, and the output on a coarsened link needs only its index and independent randomness. No knowledge of which candidate was selected is required to reconstruct the observed first list. If a list is unchanged, any of its readings may be passed through unchanged. Extra labels on coarsened lists may be ignored. The joint total variation distance including the sign from the full experiment is at most twice (1), by the product triangle inequality and data processing.

For any observation O of the fair sign J, its squared posterior mean averaged over O equals
\[
             \sup_{|a(O)|\le1} E[2Ja(O)-a(O)^2].
\]
The payoff is in \([-3,1]\). Its optimum changes by at most four times the total variation of the joint law. The reconstructed experiment can only do as well as the coarse data, which themselves are a projection of the full data. This proves (2), since \(8\cdot9000\cdot10^4\sqrt{19}<3.2\cdot10^9\).

### 5. Finite budget and physical width

For the two lists of SEED36 (11), put \(\mathcal U\) equal to their union of late links and use \(\delta_j=4\cdot2^{-l}\) for a common depth l. Keep the two original early lists and physical labels. If \(m=|\mathcal U|>0\), for a desired price \(0<\eta<1\) it suffices to choose
\[
 \delta_j\le \min\left\{\frac1{100},\
         \left(\frac{\eta}{3.2\cdot10^9\beta\sqrt m}\right)^{1/2}
                \right\},
 \qquad G_\circ\le2\epsilon-\epsilon^2-\eta,\quad\epsilon=1/150000.  \tag{6}
\]
The two inequalities together suffice for the direct first mask by SEED4 (2)–(3). When \(m=0\) only the full binary test remains. At \(m=O(s^3)\) one can instead send the approximation error to zero with \(\beta\delta_j^2\le s^{-3/2}/\log(2+s)\) for all sufficiently large s at \(\beta\ge1\). This reduces the required fine precision while leaving a large retained observation. No computational efficiency is claimed.

## Not done / not checked

**GAP:** Equation (1) compares the full and reconstructed distributions after forgetting the input indices. It gives no small conditional error at every prescribed pin or bound on the relative entropy tail of SEED16. Equation (6) still needs the retained G estimate at \(s=\lceil L_{\rm phys}/a_{\rm mesh}\rceil\), cutoff first at the fixed issued outer index and then the same outer returns. No other mask or continuum conclusion follows.

## Resume here

The proof uses a distributional reconstruction even for the full field. Its cost is paid in every link whether or not that link conveys a signal to the opposite side. To improve the retained test, seek a version whose error involves the prediction itself. Check against a product of weakly coupled pairs before invoking spatial attenuation.
