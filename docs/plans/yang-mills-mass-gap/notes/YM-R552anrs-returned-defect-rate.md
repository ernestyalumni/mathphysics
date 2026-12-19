# YM-R552anrs. Coarse spectral exclusion with nonzero returned weak defects

## Proposed result

On the native output laws used by R552an, allow the weak Poincare
defect to have a nonzero ordered upper return \(\varepsilon_k\)
at every fixed replacement level \(k\). Under its common sensitivity
assumption and the R552ak replacement estimates, superexponential
decay of \(\varepsilon_k\) in \(\log(1/a_k)\) suffices for the
same common spectral exclusion. An explicit finite exponent
of defect decay also gives a weaker rate for individual native
words. The argument uses monomial tests at suitably chosen integer
delays. It avoids estimates of the coefficients of approximating
spectral projectors.

The proof concerns the actual coarse law, with its full native
kernel. R552anr accepts the parent estimate under its explicit
hypotheses. This extension is conjectured pending independent
review. No measurement or Lean execution.

## 1. Hypotheses and growth rates

Assume R552ak/al as in R552an, common \(\eta>0,Q\ge0\)
from (5), common \(\omega>0\) in (10), and physical cube sizes
between common positive \(\ell_-\) and \(\ell_+\). The weak
defect at a finite torus and fixed level is nonnegative and
has ordered upper return \(\varepsilon_k\), for an unbounded
common sequence of levels \(k\). No joint limit in the three
indices \(N,p,k\) is assumed. We use
\(s_k=\log(1/a_k)\), which tends to infinity. At each fixed
\(k\), for any given finite combination of separated words,
take the R552ak approximation \(b_k(F)=\mathbb E[h_k(Y_k)\mid F]\).
Its uncentered magnitude is bounded by \(B_k\ge1\) on both
the output and fine fields, and its fine reflection seminorm
error is at most \(e_k\). Both bounds are uniform in the
fitting later cutoffs and periods, and hold after centering
with the same seminorm error.

R552ak (1), (5), (12), (13) imply, eventually, for every
\(c<1/8\) with \(c>0\),
\[
       e_k \le C_{f,c}\,\exp(-c s_k),\qquad
       B_k\le C_{f,D}\,\exp(D s_k),                              \tag{1}
\]
for any \(D\) larger than the maximal sum of point degrees of
the word terms. Indeed \(W_k=\exp(o(s_k))\) as shown in R552ak,
and \(\zeta_{k,d}^{-1}\) is a fixed power of the hatted
coupling \(\widehat\beta_k\) for each degree \(d\). See
MergeProof/Stove.lean 36–39 and MergeProof/Tender.lean 12,
with RG/History.lean 70–76, at November pin
c1bb5a5566b2bad9d593980d470439f815895317.
Thus \(\log(\zeta_{k,d}^{-1})=O_d(\log s_k)\).
The product and finite-sum bound on \(h_k\) gives the
exponent \(D\), allowing an arbitrarily small strict excess
over the total degree. The fixed-stop expense in R552ak (1)
is independent of \(k\), and the root error for the word
comes from the telescope over a finite number of point
approximations with bounded roots. This gives the first
bound in (1). The constants may depend on the chosen word.
The integer delay choices below are fixed before taking
the ordered returns, so no upper bound on the gaps of the
\(s_k\) schedule is needed.

## 2. A defective monomial bound

Choose the time step \(t>0\) on the aligned grid.
Write \(v\) for the centered native returned vector in the
unselected OS space, \(X=e^{-tH_{\rm OS}}\), and
\[
       M_j=\langle v,X^j v\rangle,\qquad
       b=\sup\mathrm{supp}(\mu_v)\subset[0,1],
\]
where \(\mu_v\) is its positive spectral measure and
the case \(v=0\) is trivial.
Here \(b\) is a scalar spectral edge. The finite-regulator
thermal ratios need not lie in \([0,1]\).

For any constant \(\sigma>0\), apply the covariance proof
of R552an (11)–(12) at the auxiliary resampling time
\(u=\sigma j\) to the output pairing at physical separation
\(2jt-O(1)\). Each of the two support boxes has a uniform
bound on its size \(s_f\), since all replacement stencils fit
a fixed physical box and \(n a_k\ge\ell_-\). The normalized
base distance is at least \(2jt/\ell_+-C_f\). Thus the ordered
upper return of the centered fine reflected pair at delay
\(2j\) satisfies
\[
 \mathcal L C_{b_k}(2j)
 \le C_f B_k^2\left(
 e^{-\omega\sigma j}
 + \varepsilon_k^{1/2}e^{Q\sigma j/2}
 + (1+j)e^{-(2\eta t/\ell_+-Q\sigma)j}
 \right).                                                       \tag{2}
\]
The constant can depend on \(f,\sigma\) and the fixed
uniform parameters, independently of \(k,j\). For the defect
term the square root comes from (11) in ordinary covariance
Cauchy–Schwarz, while the last term bounds the integrated
covariance derivative by (9). The coefficients of the
replacement can vary in both return indices, but the magnitude
bound, support and weak defect remain uniform. For complex
marks, real and imaginary parts give a universal factor in the
constant. The actual mean may depend on \(k,N,p\).
The equality to the fine reflected reading uses R552an (1);
the common finite positive reflection Gram then gives
\[
 \limsup_{\rm ret}\|\tau_{jt}b_{k,c}\|_{\rm ref}
 \le C_f B_k\left((1+j)^{1/2}e^{-\mu j}
                     +\varepsilon_k^{1/4}e^{\gamma j}\right),    \tag{3}
\]
where
\[
 \mu=\min\left(\omega\sigma/2,\eta t/\ell_+-Q\sigma/2\right),
 \qquad \gamma=Q\sigma/4 .
\]
Only \(\sigma\) with \(\mu>0\) are used.

In the native Gram pairing for \(M_j\), first replace the
centered word on the reflected side by its centered
approximation. Move the delay onto the reflected probe in
that term, as in R552an (4). The error is at most
\(e_k\|X^jv\|\le e_k\|v\|b^j\) in the ordered return.
The translated probe is bounded by (3). Consequently
\[
 M_j\le C_f\|v\|B_k\left((1+j)^{1/2}e^{-\mu j}
                       +\varepsilon_k^{1/4}e^{\gamma j}\right)
                  +e_k\|v\|b^j .                               \tag{4}
\]
The approximation need not have a returned vector of its own.
Equation (4) is proved for every pair of fixed integers \(j,k\)
by taking the ordered returns with those indices held fixed.
We can now choose a sequence \(j=j_k\); its divergence never
requires a joint cutoff/delay limit.

The optimal time choice in (2) for the zero-defect rate is
\[
 \sigma_*=\frac{2\eta t}{\ell_+(\omega+Q)},\quad
 \mu_*=\frac{\eta\omega t}{\ell_+(\omega+Q)},\quad
 \gamma_*=\frac{\eta Qt}{2\ell_+(\omega+Q)} .                      \tag{5}
\]
It balances the two entries in \(\mu\). This gives a
slightly stronger rate than the conservative time chosen in
R552an Section 3. The same formulas hold at \(Q=0\).

## 3. Superexponential returned defects

Suppose, on the common sequence of replacement levels,
\[
             \frac{-\log\varepsilon_k}{s_k}\longrightarrow
                           +\infty,                              \tag{6}
\]
where zero defect has infinite negative log. Then (4) forces
\(b\le e^{-\mu}\) for every word, for each fixed admissible
\(\sigma\).

Proof by contradiction. Suppose \(b>e^{-\mu}\). Choose a finite
\(\lambda>D/(\mu+\log b)\). Choose \(x_0<b\) sufficiently close
to \(b\) that
\[
        \lambda(\mu+\log x_0)>D,\qquad
        \lambda\log(b/x_0)<c .
\]
The positive spectral measure gives
\(M_j\ge \mu_v([x_0,b])x_0^j\) with
\(\mu_v([x_0,b])>0\) by the definition of its upper support edge.
Set \(j_k=\lceil\lambda s_k\rceil\). Divide (4) by
\(x_0^{j_k}\). By (1) the first, polynomial-prefactored
term tends to zero, with logarithmic exponent
\(D-\lambda(\mu+\log x_0)<0\) per unit \(s_k\).
The second tends to zero by (6), since its logarithmic
exponent is at most
\[
   D + \lambda(\gamma-\log x_0)
                         +\tfrac14\log\varepsilon_k/s_k+o(1).
\]
The last term tends to zero because
\(-c+\lambda\log(b/x_0)<0\). This contradicts the fixed positive
mass lower bound.

Taking (5), the resulting physical gap input
is the common rate \(m_*=\eta\omega/[\ell_+(\omega+Q)]\).
The determining family conclusion of R552al, if established,
extends it to all centered physical vectors in that reconstruction.
There is no need for a common bound on word degree, nor for the
\(h_k\) themselves to converge. Centering is off the unit empty
word alone, so any additional fixed vector would also violate the
common spectral exclusion.

## 4. Finite exponential returned defects

More generally, assume
\[
       \liminf_k \frac{-\log\varepsilon_k}{s_k}\ge A>0.           \tag{7}
\]
For each word with the fixed constant \(D\) in (1), (4) implies
\[
        b\le
   \exp\left(-\mu+\frac{4D}{A}(\mu+\gamma)\right).                \tag{8}
\]
The bound is meaningful when the exponent is strictly negative.

To prove it, take
\(\lambda=A/[4(\mu+\gamma)]\) and
\(j_k=\lceil\lambda s_k\rceil\).
The first term of (4) has exponential rate
\(-\mu+D/\lambda\) per unit \(j_k\).
The second has rate at most
\(\gamma+(D-A/4)/\lambda\), the same number.
If \(b\) exceeded the right side of (8), choose \(x_0\) strictly
above it and sufficiently close to \(b\) that
\(\lambda\log(b/x_0)<c\). Divide (4) by \(x_0^{j_k}\)
as above. The three terms tend to zero with strict exponential
margins. This contradicts the corresponding positive spectral
mass. The liminf in (7) suffices because these margins are strict.

At \(\sigma_*\), using \(\gamma_*/\mu_*=Q/(2\omega)\), the
per-word physical rate is at least
\[
   \frac{\eta\omega}{\ell_+(\omega+Q)}
    \left[1-\frac{4D}{A}\left(1+\frac{Q}{2\omega}\right)\right] .
                                                                    \tag{9}
\]
In particular a positive per-word result requires
\(A>4D(1+Q/(2\omega))\) in this estimate. Since \(D\) can be
taken arbitrarily near the maximal total degree of that word,
a word of only one degree-four mark would require an exponent
strictly larger than \(16(1+Q/(2\omega))\). This illustrative
condition is specific to the present bound.

A finite \(A\) alone does not produce a common rate for native
words of unbounded total degree by (9). It could yield a common
rate if a determining list had a common bound on \(D\), or if
a different approximation were to improve the degree dependence
of \(B_k\). Neither premise has been shown here. The
superexponential criterion (6) avoids the degree dependence
by choosing the comparison delays separately for each word.

## What remains

The actual native influence estimate and a weak block inequality
with a suitably small returned defect are open. The present criteria
are sufficient comparisons for defects, with the full ordered-return
and source-replacement dependencies of R552an. They do not imply
that the source has such a defect, nor that a finite exponent of
decay is impossible to exploit by a different method.
