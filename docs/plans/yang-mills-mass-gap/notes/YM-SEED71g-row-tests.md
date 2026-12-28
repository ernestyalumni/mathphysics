# YM-SEED71g. Finite directional tests for sign restoration

## Result

Use SEED71f at the original histories. Denote its sum of squared gains by \(\mathcal E\), and the number of restored links by \(N=(108s^2+27s-1)(k-1)\). For each nonnegative integer d there is a finite list of \(O(((1+\beta)(1+d))^3)\) functions of **one** restored link, fixed independently of its history. Projecting the parity update at each step onto this list gives
\[
             0\le\mathcal E-\mathcal L_d\le16 N\,4^{-d}.           \tag{1}
\]
A scalar normalization per angular cell suffices for a constant-factor version. The full row also admits positive quadrature with \(O(((1+\beta)\log(2/\epsilon))^3)\) nodes for additive error \(O(\epsilon)\), in place of resolving the cells at diameter \(O(\epsilon/(1+\beta))\).

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED71f. The PI requested the explicit cell representative estimate in §1. The analytic estimates below use only the normalized Wilson one-link tilt, including its actual history weights. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED71d-blanket SEED71e-prism SEED71f-restoration
do
    git show 104faa7c6:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. The row and the earlier quadrature

Fix the earlier history h in SEED71f §4, with the initial cut, fixed parity T and same pivot convention. Use \(p=E[T\mid h]\) and let V be the next link in these coordinates. For the total staple vector b, \(|b|\le6\beta\), put
\[
 k_b(v)=e^{b\cdot v}/Z(b),\qquad
 Q(v)=E[k_b(v)\mid h],\qquad C(v)=E[(T-p)k_b(v)\mid h].
\]
Here \(Z(b)\) normalizes against probability Haar \(\nu\). The law of V given h is \(Q\,d\nu\). Since T does not read V directly, the change in its conditional mean is \(g(V)=C(V)/Q(V)\). Thus the step gain is \(G_h=\int g^2 Q\,d\nu\). The bounds below are uniform in histories for which this disintegration holds.

For the earlier representative rule in SEED71f §5, use its omitted-law polynomial \(\widetilde a\). At representatives \(v_D\) in cells of diameter at most \(\Delta\), the log-gradient bound on the unit ball gives explicitly
\[
      \sum_D \nu(D)\widetilde a(v_D)
             \le e^{6\beta\Delta}\int\widetilde a\,d\nu .
\]
Even if the pointwise variation estimate there is charged at the representative, the summed factor is at most \(18\beta\Delta e^{12\beta\Delta}\le\epsilon\) for \(\Delta\le\epsilon/[100(1+\beta)]\), \(0<\epsilon\le1/2\). Hence the earlier \(6\epsilon\) quadrature budget stands. That rule remains available.

### 2. A real series bound on larger cells

Instead fix a partition into \(O((1+\beta)^3)\) cells of chord diameter
\[
                     \Delta_0\le 1/[48(1+\beta)].
\]
One construction uses spherical coordinates
\[
 v=(\cos x,\ \sin x\cos y,\ \sin x\sin y\cos z,\ \sin x\sin y\sin z)
\]
with \(0\le x,y\le\pi,\ 0\le z<2\pi\). The measure is proportional to \(\sin^2 x\sin y\,dx\,dy\,dz\). Subdivide each interval into equal pieces of length at most \(\Delta_0/3\) using the minimum count and the stated maximal \(\Delta_0\). Each partial speed is at most one. Assign null seams once.

Fix \(v_0\) in a cell and a chord \(w=v-v_0\) to any other point of the cell. Write \(Q_0=Q(v_0)\). In the expansion in t at zero of \(Q(v_0+tw)/Q_0\) let the nonconstant part be U. Use the submultiplicative series norm \(\|\sum f_n t^n\|_*=\sum 2^n|f_n|\). The positive mixture and \(|T-p|\le2\) imply
\[
 \|U\|_*\le e^{12\beta\Delta_0}-1<1/3,\qquad
       \|C(v_0+tw)/Q_0\|_*\le2 e^{12\beta\Delta_0}<8/3.
\]
Indeed the coefficient bound per tilt before averaging is \(k_b(v_0)(6\beta|w|)^n/n!\), including when b varies across the hidden field. Invert \(1+U\) by the geometric series, of norm at most \(3/2\). Consequently
\[
       \|g(v_0+tw)\|_*\le4,\qquad
       \|(C^2/Q)(v_0+tw)\|_*\le 12 Q_0.                           \tag{2}
\]
Each coefficient of order n is a homogeneous polynomial in w of degree n, by multiplication of the finite coefficient sums at each order. Truncating g at d and taking \(t=1\) approximates it on that entire cell to at most \(4\,2^{-d}\). A single polynomial works on the cell even though the series norm was checked along individual chords.

### 3. Paid projection, with two normalizations

Let \(\Phi\) collect a basis of ambient polynomials of degree at most d restricted to each cell and extended by zero off it. On the sphere, eliminating powers of the fourth coordinate of order at least two by \(|v|^2=1\) leaves at most \(\binom{d+3}{3}+\binom{d+2}{3}\) monomials per cell. Take a basis in the Haar space of each positive-volume cell. Define
\[
    G=E[\Phi(V)\Phi(V)^{\mathsf T}\mid h],\qquad
    a=E[(T-p)\Phi(V)\mid h].
\]
These are **ordinary** history moments. Since \(Q>0\) the finite matrix G is positive definite. The optimal lower test is
\[
 L_h=a^{\mathsf T}G^{-1}a
     =\sup_z\{2z^{\mathsf T}a-z^{\mathsf T}Gz\}.
\]
Indeed \(a=E[g(V)\Phi(V)\mid h]\). The gap \(G_h-L_h\) is exactly the squared best approximation error to g in \(L^2(Q\,d\nu)\). Equation (2) gives (1) on summing expectations of \(L_h\) over the original histories to define \(\mathcal L_d\). One can restrict the supremum to functions \(|z^{\mathsf T}\Phi|\le6\) without losing the error estimate since \(|g|\le2\) and the exhibited approximation fits this bound. In particular an ill-conditioned inverse need never be formed for this lower test.

For a scalar normalization use bases orthonormal for \(\nu(\cdot\mid D)\) on each cell D, including its constant. Let \(a_D\) be the corresponding subvector and \(q_D=\Pr(V\in D\mid h)\). The ratio of any two values of Q within D is at most \(e^\lambda,\ \lambda=6\beta\Delta_0\le1/8\). The Gram block is therefore between \(e^{-\lambda}q_D I\) and \(e^\lambda q_D I\). For
\[
                  J_h=\sum_D\frac{|a_D|^2}{q_D}
\]
we obtain
\[
        e^{-\lambda}J_h\le G_h
             \le e^\lambda J_h+16\,4^{-d}.                         \tag{3}
\]
Every component of a is a signed conditional covariance with a single-link function. The normalization uses true cell masses. There is no assertion of a uniform positive lower bound on these masses.

For \(d=\lceil3\log_2 s\rceil\), \(N\le C s^3\) gives total projection error \(O(s^{-3})\). Under the growth conditions making the two SEED71f endpoint errors vanish, the full sign has vanishing conditional information if and only if the sum of the true means of \(J_h\) vanishes. This still requires cancellation under the actual histories.

### 4. Positive integration of the nonlinear row

Use the same angular boxes as in §2. On each angle interval there exists a positive formula with \(d+1\) nodes exact on all trigonometric polynomials of degree at most d for its Haar factor. To see this, translate the interval to its center and substitute \(r=\tan(\theta/2)\) in the centered angle. A trigonometric polynomial becomes a polynomial of degree at most \(2d\) divided by \((1+r^2)^d\). Apply polynomial Gaussian quadrature to the transformed positive measure divided by this denominator, then multiply the weights at its nodes by \((1+r^2)^d\). The transformed intervals are bounded.

For completeness the monic orthogonal polynomial of degree \(d+1\) for that modified measure has \(d+1\) distinct interior zeros. Otherwise the product of factors at its interior sign changes would have lower degree and give a nonzero integral against it by constant sign. Interpolation at the zeros integrates through degree \(2d+1\) by polynomial division and orthogonality. Integrating the squares of the cardinal interpolation polynomials proves strict positivity of the weights. The resulting trigonometric formula integrates constants, so its weights sum to the original interval mass.

Tensor the three formulas within each box and use the original Haar normalization. Every polynomial in v of degree at most d has frequency at most d in each angle, so this integrates the approximants in (2) exactly. The formula uses
\[
                         O(((1+\beta)(d+1))^3)
\]
nodes, fixed before any observations. Work with the three functions \(a,c,c^2/a\) of SEED71f (7), where the notation a now means the **omitted-law numerator**, not the moment vector of §3. Apply (2) with \(Q=a/Z\) and numerator \(c/Z\), replacing \(T-p\) by T in its proof. For each of these three functions the series tail on a cell D is bounded by \(12\,2^{-d}a(v_D)\). Exactness and positivity give an integral error at most
\[
            24\,2^{-d}\sum_D\nu(D)a(v_D)
                      \le 24\,2^{-d}e^{1/8} Z.
\]
Take \(d=\lceil\log_2(32/\epsilon)\rceil\), \(0<\epsilon\le1/2\). Each error is then at most \(\epsilon Z\). In the normalized gain, the first ratio changes by at most \(2\epsilon\), and the squared mean changes by at most \(4\epsilon\), since both discrete and exact means have absolute value at most one.

Finally one can evaluate both numerators at these nodes by the **different** polynomial approximation in b from SEED71f §5, of degree \(O(1+\beta+\log(1/\epsilon))\). Apply its pointwise estimate under the discrete positive measure. The same \(8\epsilon\) bound holds relative to its own discrete normalizer. The resulting row error is at most \(14\epsilon\), with total \(14N\epsilon\). For \(\epsilon=s^{-5}\) this is \(O(s^{-2})\). This is an exact-arithmetic size and truncation estimate. It does not include numerical node construction, finite-precision errors or any sampling error.

## Not done / not checked

**GAP:** No estimate here bounds the signed covariance sum in (3) as the spacing goes to zero. The true posterior over the hidden labels and the distribution of the earlier restored links remain in every row. The unsigned chart information is separate. Preserve the cutoff first at each fixed issued index and then the original outer returns.

## Resume here

Test a spatial estimate on the cell-normalized covariance vector in (3) against the fixed parity T. The pointwise polynomial approximation is already paid. A small total needs a bound on the signed covariances themselves.
