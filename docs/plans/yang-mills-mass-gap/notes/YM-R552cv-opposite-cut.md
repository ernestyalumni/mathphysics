# YM-R552cv. How much of a time difference must one slice predict?

## Result

A fraction \(\theta>q\) of a reflected time difference visible
on one slice suffices with the CI sign for an open native
exclusion of width \(\log(\theta/q)/(2h)\). It is enough to
recover that fraction at arbitrarily late fixed shifts. An exact
residual formula and a conditional Wilson bridge bound test the
fraction. An independent-bit family has full visibility even
though conditional TV tends to one. For CU's half-delay stencil
only a single prediction residual enters the sufficient direction.
The physical Wilson estimates remain open.

## Labels

**Conjectured** pending independent review. **Source-claims**
for R551-period's ordinary transfer, the native preparation
in CI, BF and AM, and CU `0c6c7513b` for notation. The proofs
below keep both thermal orientations and the issued spatial
volume. No assumption of independent temporal halves is made.

## Evidence

### 1. A finite test with no full-slice memory hypothesis

Use the ordinary unselected periodic SU(2) Wilson law of CU.
Fix integer physical \(h\ge1\), \(0<q<1\). For bounded invariant
complex future readings \(u,v\) set
\[
 C_{u,v}(s)=\mathbb E[(\Theta u)(\tau_s v)],\qquad
 D(u)=C_{u,u}(0)-C_{u,u}(2h).
\]
Here reflection includes conjugation and the action on links.
For a single-slice disk \(g=g(X_0)\), \(D(g)\) is CU's
\(D_g\), nonnegative by stationarity. Write
\[
 B(g)=-q C_{g,g}(0)+(1+q)C_{g,g}(2h)-C_{g,g}(4h),
 \qquad \sigma=\sup_{|g|\le1} B(g).
\]
Suprema use invariant disks which may vary with both regulators.

Take a bounded invariant future disk \(w\) supported in \([0,L]\)
with all margins included. Write \(w_k=\tau_k w\), \(G_k=D(w_k)\).
For an integer \(k\ge h\), \(P>2(L+k)+4h\), use
\[
 M_k=\mathbb E[w_k-w_{k+2h}\mid X_0],\qquad
 V_{k,\delta}=\sup_g\frac{|\mathbb E\overline g M_k|^2}{D(g)+\delta}
 \quad(\delta>0).
\]
Only \(g\) is optimized. The denominator protects vanishing
directions under an absolute sign error. With
\[
 \epsilon_1=\frac{2h}{e(P-4h)},\qquad
 \epsilon_2=\frac{2h}{e(P-2(L+k))},
\]
we have
\[
 |\mathbb E\overline g M_k|^2
 \le (q D(g)+\sigma+2\epsilon_1)(G_{k-h}+2\epsilon_2).       \tag{1}
\]

To verify this, use an energy basis of the positive transfer
on the physical space at positive coupling. For a band of width
\(W\) with marked transfer \(A_u\), define the array
\[
 U_{ij}=S(P)^{-1/2} (A_u)_{ij} e^{-(P/2-W)E_j},
 \qquad t_{ij}=e^{-h(E_i-E_j)} .
\]
Use spatial half weights and divide transfer powers by the
ground scalar. The array is unchanged by padding at the far
end. For \(g\) use width zero and its multiplication matrix.
The thermal formula of R551-period (1)–(3) gives
\(C_{u,v}(nh)=\sum\overline U_{ij}t_{ij}^{n}V_{ij}\)
when the two widths and the delay fit. Here \(V\) denotes
the array for \(v\). Translation by \(h\) multiplies an array
by \(t\), by adding a near transfer factor. For a disk the
array norm squared is at most one. Moreover
\[
 \sum_{t>1} t^{(P-2W)/h}|U_{ij}|^2\le1                       \tag{2}
\]
by the opposite endpoint reading, also a bounded product.
These statements include excited pairs. Zero differences
disappear from every decrement below.

Use \(a=1-t^2\). The cross reading in (1) is the pairing
of the arrays of \(g,w_{k-h}\) with multiplier \(at\).
Cauchy–Schwarz with absolute weight \(|a|\) gives the two
squared norms with multipliers \(|a|t^2,|a|\), respectively.
With the signed weight the first norm expression would be
\(qD(g)+B(g)\), the second \(G_{k-h}\).
On \(t=e^{h\omega}>1\), \(t^2-1\le2h\omega t^2\).
Using (2) with widths zero and \(L+k-h\) bounds the two
reverse magnitudes by \(\epsilon_1,\epsilon_2\) since
\(\sup_{\omega>0}\omega e^{-b\omega}=1/(eb)\).
Taking absolute weights costs twice each magnitude.
This proves (1) without dropping a negative orientation
inside a mixed pairing.

### 2. Ordered visibility and the rate

Use \(\mathcal L=\limsup_p\limsup_N\) and
\(\mathcal I=\liminf_p\liminf_N\), cutoff first at each
issued period \(P_p\), then the same outer return. Assume
CI's \(\mathcal L\sigma=0\). For fixed \(k,\delta\),
(1) implies on any common two-stage Gram subsequence
\[
 \limsup_{\rm outer}\limsup_{\rm inner} V_{k,\delta}
                    \le q G_{k-h}^{\infty}.                     \tag{3}
\]
Indeed after division the first factor is at most
\(q+(\sigma+2\epsilon_1)/\delta\) and the second is bounded.
Superscript \(\infty\) denotes the chosen two-stage limit.

Here is one uniform sufficient input. Fix one \(\theta\in(q,1]\)
for the family. For each fixed copied template disk of CI
Section 4 and each \(\eta>0\), require arbitrarily large
integers \(k\) with
\[
 \lim_{\delta\downarrow0}\mathcal I
       [V_{k,\delta}-(\theta-\eta)G_k]\ge0.                     \tag{4}
\]
The limit exists by monotonicity. All shifts are fixed before
either return. It would suffice to impose the corresponding
comparison along each common Gram extraction, using the upper
return there in (3). The good shifts could then depend on that
extraction. Do not combine an unconditioned upper return for
visibility with a different subsequence for the Gram readings.

As in CI (8), prepare the bounded fine conditional pullbacks
of the copied products at each sufficiently fine fixed opening.
Scale each by a fixed nonzero constant into the disk. Include
all site, frame, tag and noise margins so the two reflected
copies use disjoint seeds given the fine field, as in BF.
Apply only the common Gram input AM Sections 3–4. For the
centered auxiliary vector \(u\) and the squared shift \(X\),
\[
 G_k^\infty=\langle u,X^k(1-X^h)u\rangle,\qquad 0\le X\le I .
\]
The centering terms cancel. No Gram convergence of the
optimizing disk \(g\) is needed. Equations (3) and (4)
give \((\theta-\eta)G_k^\infty\le q G_{k-h}^\infty\)
at arbitrarily large \(k\).

Unless the measure \((1-x^h)d\mu_u(x)\) is supported at zero
or vanishes, these moments have positive denominators for
\(k>h\). Their ratios \(G_k^\infty/G_{k-h}^\infty\) tend to
\(s^h\) for \(s\) the supremum of its support. Indeed normalize
by the moment of order \(k-h\). Every region below \(s-b\)
has exponentially smaller weight than the region above
\(s-b/2\) for \(0<b<s\). Thus \(s^h\le q/\theta\) on letting
\(\eta\downarrow0\). This excludes mass of \(u\) on
\(((q/\theta)^{1/h},1)\), also in the exceptional cases.
Apply AM (4) at arbitrarily fine fixed openings to the
determining vectors and use the reducing native subspace
where \(X=e^{-2H}\). The resulting open exclusion is
\[
                  (0,\log(\theta/q)/(2h)).                     \tag{5}
\]
The argument does not count zero modes.

### 3. An actual Wilson bridge check for (4)

Completing a scalar square on each disk gives the exact identity
\[
 G_k-V_{k,\delta}=\inf_{g,\,c\in\mathbb C}
             \{D(w_k-cg)+\delta |c|^2\}.                        \tag{6}
\]
The cross term is the conditional score pairing used in (1).
The finite decrement on a general band can be negative.
With fixed \(\delta\) the minimizing scalar for any disk
has modulus at most \(2/\delta\). Thus (2) bounds the negative
part of the right side by
\((1+2/\delta)^2\,2h/[e(P-2(L+k)-2h)]\).
In particular the word “fraction” refers to returned readings.

Take \(g=\mathbb E[w_k\mid X_0]\) and \(c=1\).
By reflection positivity \(C_{w_k-g,w_k-g}(2h)\ge0\).
Cut at zero and at the aligned opposite slice \(H_0=P/2\).
Given this pair the two halves are independent reflected
bridges. Consequently
\[
 G_k-V_{k,\delta}\le\delta+
 \mathbb E\,{\rm Var}\big(\mathbb E[w_k\mid X_0,X_{H_0}]
                                      \mid X_0\big).            \tag{7}
\]
Indeed the second term equals \(C_{w_k-g,w_k-g}(0)\).
For Wilson this is a specific two-boundary integral. Use
\(W=L+k\), density \(K_{H_0}(x,z)^2/S(P)\) against product
Haar, and inside the variance use
\[
   (A_{w_k}K_{H_0-W})(x,z)/K_{H_0}(x,z).
\]
No averaging over independently redrawn boundary pins enters.
It suffices that the upper return of this variance minus
\((1-\theta+\eta)G_k\) be nonpositive on the shifts of (4).
The full residual in (6) can be smaller still, since it only
pays a decrement. These are conditional estimates for the
specified marks. They require neither a TV supremum on a full
spatial face nor a condition on every rare pin.

### 4. Shortening CI with just one residual

For \(r=\sqrt q\) use CU's \(L(g)=-r C_{g,g}(0)+
(1+r)C_{g,g}(h)-C_{g,g}(2h)\) and \(\ell=\sup_g L(g)\).
In this section take \(P>4h\), and write
\[
 p(t)=(1-t)(t-r),\quad b(t)=(1-t^2)(t^2-q),\quad
 \gamma=(1+r)/(1-r).
\]
In the array calculus the respective multipliers are \(p,b\).
Since
\[
 b-2r(1+r)p=(1-t)(t-r)^2(t+1+2r),
\]
the negative part occurs only at \(t>1\), with magnitude
at most \(4(t-1)t^3\le 4h\omega t^4\). Thus (2) gives
\[
                  2r(1+r)\ell\le\sigma+2\epsilon_1 .            \tag{8}
\]
This direction is unconditional.

Conversely let \(Tg=\mathbb E[g(X_h)\mid X_0]\),
\(e_g=\tau_h g-Tg\), \(z_g=\tau_h g-rg-\gamma e_g\),
and \(f=(Tg+rg)/(1+r)\), a disk. Define
\[
 D_r(u)=r C_{u,u}(0)+(1-r)C_{u,u}(h)-C_{u,u}(2h).
\]
Its multiplier is \((1-t)(t+r)\). There is an exact identity
\[
 (1+r)^2 L(f)-\frac{2r}{1+r}B(g)
                  +\frac{2r}{1-r}D(e_g)=\gamma^{-1}D_r(z_g).      \tag{9}
\]
Indeed for array entries \(G,E\) of \(g,e_g\) the left
integrand is
\[
 p|(t+r)G-E|^2-\frac{2r}{1+r}b|G|^2+
                         \frac{2r}{1-r}(1-t^2)|E|^2 .
\]
Expanding gives exactly \((1-t)(t+r)|(t-r)G-\gamma E|^2/\gamma\).
For example the coefficient of \(|E|^2\) is
\(p+2r(1-t^2)/(1-r)=\gamma(1-t)(t+r)\).
For \(t>1\) use \((t-1)(t+r)\le t^2-1\).
Using (2) at width \(h\), the right side of (9) is bounded
below by \(-\gamma^{-1}(1+r+2\gamma)^2\epsilon_1\).
Thus it suffices for CI that \(\mathcal L\ell=0\) and
\(\mathcal L\sup_g D(e_g)=0\). Only the translated single
slice appears in this last cost. As in (7),
\[
 D(e_g)\le C_{e_g,e_g}(0)=
 \langle g,(P_{2h}-T^2)g\rangle
 =\mathbb E\,{\rm Var}(\mathbb E[g(X_h)\mid X_0,X_{H_0}]\mid X_0).
\]
The first equality uses the conditional mean on the center
slice for both mixed terms. Equation (9) retains the subtraction
at lag \(2h\). Passing from CI to native vectors still needs
a separate input such as (4).

### 5. Full visibility with conditional TV tending to one

Extend the bit checks of CI Section 6 and CJ. At period \(P\)
use \(n=\lceil e^{3\lambda P}\rceil\) independent fair bits,
with one-bit transition
\(K_s(x,y)=(1+xy e^{-\lambda s})/2\) on signs.
Use the periodic path law and choose \(e^{-2h\lambda}<q\).
Any aligned subdivision realizes the same fixed-time readings.

On a degree \(j\) Walsh character the conditional lag operator
has eigenvalue \(\rho_s^j\), with
\(\rho_s=(e^{-\lambda s}+e^{-\lambda(P-s)})/(1+e^{-\lambda P})\).
The cosh formula gives \(\rho_{4h}\ge\rho_{2h}^2\) by log
convexity. Hence for \(j\ge1\) the sign eigenvalue is at most
\((1-\rho_{2h}^j)(\rho_{2h}^j-q)\le0\) eventually.
The constant mode cancels. Thus \(\sigma=0\) eventually,
uniformly in the number of bits.

Fix a physical \(W>0\) and condition on \(X_0\). For one
bit, take \(x,y\) at \(-W,W\) relative to its initial sign.
With \(a=e^{-\lambda W},\ d=e^{-\lambda(P-2W)}\), the joint
law is
\[
      \frac{(1+ax)(1+ay)(1+dxy)}{4(1+a^2d)}.
\]
Its mean per sign is \(m=a(1+d)/(1+a^2d)\) and its covariance
is \(b=d(1-a^2)^2/(1+a^2d)^2\). The one-bit conditional
prediction operator between endpoints in their true marginals
has nonconstant eigenvalue \(b/(1-m^2)=O_W(d)\).
The product operator has the same centered norm, by tensoring
the normalized constant and centered coordinates. For any
future disk up to \(W\), given the center, project its two
reflected copies onto their respective endpoints. The interiors
separate given the three slices. The projected centered readings
have conditional norm at most one. Their covariance is therefore
at most \(b/(1-m^2)\) in modulus. This bounds exactly the
opposite variance in (7) by the reflected identity there.
For every fixed \(k\) take \(W=L+k\), so (4) holds with
\(\theta=1\) after sending \(\delta\) down to zero.

Yet the empirical average of \((x-m)(y-m)\) over the bits
has expectation \(b\) under the joint law and zero under the
conditional product. Each variance is at most \(16/n\).
Threshold at \(b/2\). Both error probabilities tend to zero by
Chebyshev since \(n b^2\to\infty\). Thus CL's \(\Delta\)
at every fixed positive width tends to one. This control
separates hypotheses in positive transfers. Its exponential
multiplicity is artificial and says nothing about the Wilson
density of states.

### Source checks

The following passages were read in the paper worktree.

```sh
git merge-base --is-ancestor 0c6c7513b HEAD
N=docs/plans/yang-mills-mass-gap/notes
sed -n '97,202p' "$N/YM-R551-period-correction.md"
sed -n '174,234p' "$N/YM-R552am-replacement-budget.md"
sed -n '215,253p' "$N/YM-R552bf-restart-clarifications.md"
sed -n '196,265p;315,351p' "$N/YM-R552ci-open-return.md"
sed -n '360,400p' "$N/YM-R552cj-conditional-memory.md"
sed -n '353,394p' "$N/YM-R552cl-angular-memory.md"
sed -n '23,134p' "$N/YM-R552cu-midpoint-sign.md"
```

## Not done / not checked

**GAP:** Both the actual Wilson sign and relative visibility (4)
remain unproved. Equation (9) could help with the first only
if the shorter sign and its loss are paid. The estimates in
(1) and (8)–(9) cover finite thermal orientations. They do
not bound a finite witness's distance to its native limit.
No computation, continuum claim or conclusion about confinement.

## Resume here

For a fixed bounded copied mark compare \(M_k\) with local
conditional expectations on the center slice. A single
explicit disk at each fixed shift suffices if its squared
pairing divided by its own regularized decrement reaches
the fraction in (4). Check the energy cost of that disk
before optimizing its correlation.
