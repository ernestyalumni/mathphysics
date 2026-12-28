# YM-SEED71qvn. The centered risk and the cost of joint replacement

## Result

Keep the actual radial layer of SEED71qvm, with \(N\asymp s^3\) separated candidates, \(g=m_{r-1}\), \(m=m_r\), and \(\Delta=E(g-m)^2\). Let X denote \(X_r\). For the replacement there write \(X^I\) for the synthetic observation. For uniform k-site masks, in the true coupling
\[
 E|m(X)-m(X^I)|^2
        \le 2\sqrt\Delta\sqrt{\exp(C k^2/N)-1}.                    \tag{1}
\]
This gives a bound on the visible single-link conditional variances and on the support sizes in a separate hidden conditional decomposition. In particular at the minimizing radius, the mean true one-site loss is \(O(s^{-2})\).

There is also a limitation for joint reconstruction. For \(\beta\ge1\), if one erases a k-subset independently of the field and replaces it using only the unerased visible coordinates and independent randomness, the full joint law including hidden links is distinguishable from the original with both errors at most \(C e^{-c k^2/N}\). This holds for arbitrary mask probabilities on k-subsets and arbitrary joint decoders satisfying the input restriction. Thus the scale in the joint second moment of SEED71qvm cannot be removed by improving the one-site proposal. An upper bound on signed risk could avoid this full second moment.

## Labels

**Conjectured** pending independent review. **Source-claims** for the actual layer and the upper second moment. The PI pointed out the exact squared change identity, suggested the conditional component bound, checked the latitude argument and suggested the entropy test in §5. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED71qvc-radial-response SEED71qvk-inward-contraction SEED71qvl-conditional-overlap SEED71qvm-simultaneous-erasure
do
    git show 0ee985afc:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. Center the risk before Cauchy

Write \(X=(A,U)\), where \(U=(u_i)_{1\le i\le N}\) are the packed positive j links of SEED71qvm §1 at time \(-r\), with spacing eight, and A is everything else observed. The full raw complement H of U fixes A and g. The conditional law of U at H is a product of one-link densities \(p_i\) against probability Haar. The independent replacement draws at the masked sites use \(Q_i\) from that section, depending on A only. Put
\[
 L_I=\prod_{i\in I} Q_i(u_i)/p_i(u_i),\qquad L=E_I L_I .
\]
SEED71qvm §3 gives \(E L^2\le\exp(C k^2/N)\). The mask and all proposal seeds are independent of the original field. Since \(m=E[g\mid X]\), conditioning on X and those seeds gives the exact identity
\[
 \begin{split}
 E|m(X)-m(X^I)|^2
   &=E|g-m(X^I)|^2-\Delta\\
   &=E[(L-1)(g-m(X))^2].                                           \tag{2}
 \end{split}
\]
Indeed H stays fixed and the synthetic pair of H and the link array has density L relative to the ordinary law after forgetting I. Now \(E L=1\) and \(E(g-m)^4\le4\Delta\). This proves (1).

At fixed I the risk of estimating m using \(A,U_{I^c}\) is at most the left side of (2) for that choice, by projection. The upper bound on the average risk continues to hold with additional observations such as transport products. In particular put
\[
 E_i^X f=E[f\mid A,U_{\{i\}^c}],\qquad
 \mathcal L_X=\sum_{i=1}^N(\mathrm{Id}-E_i^X).
\]
Taking \(k=1\) and summing gives
\[
 \langle m,\mathcal L_Xm\rangle
    =\sum_i E\operatorname{Var}(m\mid A,U_{\{i\}^c})
    \le C\sqrt{N\Delta}.
                                                                    \tag{3}
\]
This is a visible estimate. At the minimizing radius the sum is \(O(s)\). The nonnegative self-adjoint operator on the left has
\(\|{\bf1}_{[d,\infty)}(\mathcal L_X)m\|_2^2\le C\sqrt{N\Delta}/d\)
for every \(d>0\). Its summands need not commute, so spectral values here do not count coordinates.

### 2. Conditional support and its projection

In the product law at H write \(m=\sum_D m_{H,D}\) for the Hoeffding decomposition in U. Each component uses \(U_D\) at fixed H and has zero integral in each of those coordinates. These components are obtained by multiplying the centered projections on D and the averaging projections off D. At \(H,U_{I^c}\) the true and proposed blocks are independent. Their squared prediction difference pays at least the variance of the true prediction there. Averaging this variance and using orthogonality gives
\[
 E_H\sum_D\left(1-\frac{\binom{N-|D|}{k}}{\binom Nk}\right)
       \|m_{H,D}\|_{2,H}^2
 \le 2\sqrt\Delta\sqrt{\exp(Ck^2/N)-1}.
\]
Already \(E\operatorname{Var}(m\mid H)\le\Delta\) since H fixes g. Combine this with the \(k=1\) bound to get
\[
 E_H\sum_{|D|\ge d}\|m_{H,D}\|_{2,H}^2
 \le\min\{\Delta,C\sqrt{N\Delta}/d\},\qquad 1\le d\le N.             \tag{4}
\]
In particular the new estimate can improve the mass bound in the upper range \(d\gg\sqrt{N/\Delta}\) when \(\Delta>0\). At \(d\asymp N\) it gives \(O(s^{-2})\) at the minimizing radius.

Conditioning the partial sum \(\sum_{|D|<d}m_{H,D}\) on X approximates m to squared error at most (4). But the posterior used in this operation is
\[
 d\Pr(H\mid A,U)\ \propto\ \prod_i p_i(u_i)\,d\Pr(H\mid A).
\]
Even the empty component can acquire dependence on the entire observed vector. For m itself the empty term is \(b=E[m\mid H]\), and
\[
 m-E[b\mid X]=E[g-b\mid X],\qquad
 \|g-b\|_2^2=\Delta-E\operatorname{Var}(m\mid H).
\]
Restricting \(E[b\mid X]\) to a prescribed list of inputs would require another estimate.

### 3. The range of the empty component

At finite cutoff and any \(\beta>0\) one has
\[
 \overline{\{E[f(H)\mid X]: f\ \text{bounded measurable}\}}^{\,L^2(X)}
                         =L^2(X).                                   \tag{5}
\]
This is a statement about the class of H-only inputs, with no uniform bound on the sizes of the inverse images. It uses the actual inward neighbor of each link.

Pair \(u_i\) with the parallel positive j link one time step inward at time \(-r+1\). Write \(w_i\) for that link transported by the two time rungs so that the common plaquette has real part \(u_i\cdot w_i\). Let J be the entire raw complement of the pairs. It fixes A and the rungs. Indeed the inward links have distance \(r-1\), outside the chart and P, and none is part of X. The spacing prevents any face from meeting distinct pairs. The two members of a pair have just one common face. The change to \(w_i\) preserves Haar and the conditional law at J factors over pairs with densities
\[
       Z_i^{-1}\exp\{\beta(a_i\cdot u_i+b_i\cdot w_i+u_i\cdot w_i)\},
          \qquad |a_i|,|b_i|\le5 .                                  \tag{6}
\]
The fields \(a_i,b_i\) depend only on J. In these coordinates \(H=(J,w)\).

If a real \(F(X)\in L^2\) annihilates the left side of (5), then \(E[F\mid H]=0\). Fix almost every J. The function
\(G(u)=F(A,u)\exp(\beta\sum_i a_i\cdot u_i)\)
belongs to product Haar \(L^2\), by strict lower and upper bounds at this finite cutoff. Equation (6) gives
\[
                  \int G(u)e^{\beta u\cdot w}\,du=0
\]
for Haar-almost every w, identifying the arrays with vectors in \(\mathbb R^{4N}\). Multiply by \(G(w)\) and integrate. The left side becomes
\[
        \sum_{n\ge0}\frac{\beta^n}{n!}
                     \left\|\int G(u)u^{\otimes n}\,du\right\|^2.
\]
Absolute summability follows by \(|u\cdot w|\le N\). Every polynomial moment vanishes. Polynomials separate points on the compact product of spheres and are dense there, proving (5).

This also proves density for the range of the map \(F\mapsto E[E[F\mid H]\mid X]\) on bounded visible F. Its extension to \(L^2(X)\) is self-adjoint and the quadratic form is \(\|E[F\mid H]\|_2^2\). We just proved that its kernel is trivial. Bounded inputs suffice by truncation.

In particular one cannot infer input support from hidden support size alone. Even on the charged subspace one can average a sequence of approximants with the charge character. The layer center transformations preserve the joint law, act separately on X and H and thus commute with the conditional projection. Equation (5) does not describe the range with \(|f|\le1\) or with f required to use only \(X_{r-1}\).

### 4. A uniform joint witness

Assume \(\beta\ge1\). We also allow \(|a_i|\le11\) in (6) for the product experiment of §6. At each J choose a measurable unit vector \(z_i\) perpendicular to both \(a_i,b_i\) in \(\mathbb R^4\), for example by projecting the first usable basis vector onto their common orthogonal space and normalizing. Write
\[
 \xi_i=\operatorname{sgn}(z_i\cdot u_i),\qquad
 \zeta_i=\operatorname{sgn}(z_i\cdot w_i),\qquad
 c_i=E[\xi_i\zeta_i\mid J].
\]
Use \(+1\) at a zero. At J both signs are fair by simultaneous reflection in \(z_i^\perp\). Given the two perpendicular projections onto that hyperplane, the conditional expectation of the product is
\(\tanh(\beta |z_i\cdot u_i||z_i\cdot w_i|)\).

There is an absolute \(c_0>0\) with
\[
                         c_i\ge c_0.                                \tag{7}
\]
To see this, fix one quaternion of the pair. The other has a tilt \(e^{\beta b\cdot u}\) with \(|b|\le12\). In the coordinate \(y=z_i\cdot u\) at fixed perpendicular direction \(v\in S^2\) the log weight is, up to an additive constant,
\[
 \tfrac12\log(1-y^2)
   +\beta[(b\cdot z_i)y+(b\cdot v)\sqrt{1-y^2}].
\]
Its second derivative has absolute value at most \(C\beta\) for \(|y|\le1/2\). From each \(|y|\le1/4\) integrate toward the sign of the first derivative for distance \(1/(4\sqrt\beta)\), using either direction for derivative zero. Taylor bounds the log decrease by an absolute constant throughout. Thus the normalized central density is at most \(C'\sqrt\beta\). A union bound gives conditional probability at least \(1/2\) at J that both absolute coordinates exceed \(c/\sqrt\beta\) for a small absolute c. This proves (7).

### 5. Entropy, testing and the actual second moments

Let \(\mathbb P\) be the joint Wilson law and \(\widetilde{\mathbb P}\) the law after reconstruction, forgetting the mask. The mask may be chosen from J and independent randomness only. The reconstruction keeps J, all w and the unerased u unchanged. In generating replacements it may use J, the mask, the unerased pairs and independent randomness. **No auxiliary input may read any erased pair.** This excludes, in particular, any product data that can reveal an erased link when combined with the other factors.

Use the same statistic on both fields,
\[
                        T=\sum_{i=1}^N(c_i-\xi_i\zeta_i).
\]
The centering uses the actual means at J. By conditional independence and the bounded-variable exponential inequality,
\(E_{\mathbb P}e^{\lambda T}\le e^{N\lambda^2/2}\).
At each erased site the retained hidden sign is fair given J, the mask, the unerased pairs and the proposals. At every unerased site the original mean is preserved conditional on J and the mask. Thus \(E_{\widetilde{\mathbb P}}T\ge c_0 E|I|\). Testing relative entropy by \(\lambda T\) and optimizing gives
\[
 D(\widetilde{\mathbb P}\Vert\mathbb P)\ge
            \frac{c_0^2(E|I|)^2}{2N},\qquad
 \log E_{\mathbb P}L^2\ge D(\widetilde{\mathbb P}\Vert\mathbb P)     \tag{8}
\]
with the second inequality for density L by Jensen. The first also holds for singular laws.

For masks of fixed size k the test \(T\ge c_0 k/2\) has both errors at most \(C e^{-c k^2/N}\). Under the original law use the exponential bound above. Under reconstruction the centered sum off I has its original conditional tail at J and I. On I the sum of the sign products has the fair independent sign tail after additionally conditioning on the unerased pairs and proposals. If the test fails, one of these two deviations costs at least \(c_0 k/4\). This split requires no independence between the two sums.

For the proposals of SEED71qvm, there is a matching lower bound on the **actual** joint overlap factors \(B_i=\int Q_i^2/p_i\). At J, \(Q_i\) is fixed since its tangential staples miss all pairs. In the i-th pair law (6) the change of measure \(Q_i/p_i\) gives mean zero to \(\xi_i\zeta_i\). Cauchy against \(\xi_i\zeta_i\) therefore gives
\[
 E[B_i\mid J]-1=E[(Q_i(u_i)/p_i(u_i)-1)^2\mid J]\ge c_i^2 .
\]
The factors \(B_i\) are independent at J since each then uses only \(w_i\). In particular \(E\prod_{i\in D} B_i\ge(1+c_0^2)^{|D|}\) for every deterministic D. For any field-independent distribution on k-subsets with independent copies I and I',
\[
 E L^2
   = E_{I,I'}E\prod_{i\in I\cap I'} B_i
   \ge (1+c_0^2)^{k^2/N}.                                          \tag{9}
\]
Here Jensen uses \(E|I\cap I'|=\sum_i\Pr(i\in I)^2\ge k^2/N\). Together with the uniform-mask upper bound in SEED71qvm this fixes the order of the logarithmic joint cost.

### 6. A product-preserving version

Extend each packed link by the next positive link \(v_i\) along j. Keep \(y_i=u_i v_i\), erase the two separate readings on each masked pair of steps, and require the reconstruction to preserve the product. Redefine J to consist of the raw complement of the triples \((u_i,v_i,w_i)\) and all the \(y_i\). Give no other reading of erased triples, except quantities determined by J and the unerased triples. The input rule of §5 now uses this J.

No plaquette meets \(v_i\) and either of the other two links since the j steps are different. Spacing still separates distinct triples. In product Haar change coordinates by \(v_i=u_i^{-1}y_i\), preserving Haar and giving a real linear isometry in \(u_i\) at fixed \(y_i\). Consequently the conditional density of \((u_i,w_i)\) at J still has form (6), with an extra linear field of size at most six on \(u_i\). This is the \(|a_i|\le11\) case of §4. Both the test and (8) hold unchanged for k such blocks. Equation (9) is for the specific single-link proposals above.

## Not done / not checked

**GAP:** The joint test uses hidden inward neighbors. It need not distinguish laws on X or even on \((g,X)\). In particular (8) does not give a lower bound on the visible erasure risk. Equations (3)–(5) do not give the small approximation error for the specific charged bank of SEED71qvk. The physical sign and the full selector remain open.

## Resume here

Keep the inward prediction in (2). Conditioning its right side on \((g,X)\) replaces L there by \(E[L\mid g,X]\) exactly. A bound on that projected density, or on its pairing with the squared error, could avoid the joint cost. For the visible operator in (3) one needs a comparison on the actual charged residual before using a spectral tail to discard coordinates.
