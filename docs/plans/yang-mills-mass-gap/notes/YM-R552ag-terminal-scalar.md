# YM-R552ag. A conditional response formula for the Wilson trace normalization

## Result

The forward scalar in R552af admits a product test using the actual
one-step Wilson block posteriors. One radial second derivative per level
suffices, with no assumption of signed symmetry of the intermediate
coefficient arrays. The differentiated output can have bounded physical
support shrinking at high levels. The other output links still have
flat pins. Equation (9) specifies the response bound that would rule
out absolute-power clipping of the physical smear. Its sign and size
at running coupling remain open.

## Labels

**Conjectured** for these paper deductions. **Source-claims** for the
November construction hypotheses, R552af and its dependencies. No
measurement, formal verification or independent review.

## Evidence

### 1. The normalized one-mark recursion

Work with a `Makes` family, its `Selected` history, and its calibrated
grade-four `Based` transfer for fundamental SU(2). Hold cutoff \(N\)
and issued period index \(p\) fixed. Let \(r=\mathrm{ref}(4)\),
\(r\le m\le N\), and abbreviate the side, spacing, block length,
running inverse coupling, threshold, cover radius, support exponent
and column allowance by \(n_m,a_m,L_m,\beta_m,\theta_m,B_m,
\sigma_m,C_m\). Thus \(a_{m+1}=a_m/L_m\). The threshold is
`clock.threshold`, distinct from the stage parameter named `theta`.
Take as **input** the reference quadratic \(Q\) of R552af Section 2
in frame coordinates, before applying any terminal inverse.
Write \(x_m\) for `(T.entries m Q).x`, \(D_m\) for its full inserted
density at zero, and \(R_m\) for the unmarked density `Rep.eval`.
In this note \(M_m=D_m/R_m\), with no factor \(a_m^{-4}\).
Write \(P_m(U,V)\) for the actual `StepData.density` using
\(\beta_{m+1}\), input \(U\) at \(m+1\) and output \(V\) at \(m\).
Then
\[
 R_m(V)=\int P_m(U,V)R_{m+1}(U)\,dU,\qquad
 M_m(V)=L_m^4\,\mathbb E_{m,V} M_{m+1}(U),                       \tag{1}
\]
where the posterior has density \(P_m(U,V)R_{m+1}(U)/R_m(V)\)
against product probability Haar.

Indeed the final \(R_N\) is the bare Wilson density and
\(M_N=D_{\mathrm{section}}(\theta_N^{-2}Q)\) by `encode`.
Apply `History.Transfer` and `Based.unnormalized`. All unmarked
densities are strictly positive everywhere by backward induction.
For each input the likelihoods sum to one and every bond noise is
strictly positive and bounded above and below on the compact group
at fixed regulator. Thus even the flat posterior in (1) is specified
pointwise by these formulas. The source identities are function
equalities. Conditioning via an unspecified version on a null set
would not suffice. The \(M_m\) are bounded at each fixed regulator
by (1) from the compact polynomial at the starting level. No such
bound uniform in cutoff is assumed. Signed permutations around the
origin leave \(M_m\) invariant by the section law, \(Q\) invariance,
kernel symmetry, Haar invariance and (1). This is a statement about
the **whole function**.

Let \(z_m=\mathrm{core}(x_m)\), removing the unit coordinate. It
cannot be zero. Otherwise subtract a multiple of the input
\(a_N^4 e_0\) from \(Q\) to make the entire \(x_m\) zero, using
`unit_coord` and `linear`. The `back` bound propagates zero to
\(N\), where `bare_coord` contradicts independence of \(Q,e_0\).
This observation permits normalization even for badly conditioned
arrays.

### 2. Extracting the core from a radial derivative

Fix a unit color \(X\). For an antisymmetric real \(4\times4\)
matrix \(A\) with \(\sum_{i<j}A_{ij}^2=1\), let \(J(A)\) have only
the linear potential \(X A x\). Use the one-parameter output
\[
 V_m(s,A)_e=\exp(s W_e),\qquad
 W_{(x,i)}=\theta_m X\sum_j A_{ij}\operatorname{lift}(x)_j\,
                        {\bf1}_{\{x,x+\hat i\in\mathcal B_m\}} .
\]
Write \(h_m(A)=\tfrac12\partial_s^2 M_m(V_m(s,A))|_{s=0}\).
Here \(\mathcal B_m\) is the closed max-distance ball about zero.
The radius \(d_m\) contains the fixed stencil and satisfies
\(d_m<n_m/10\). A choice valid at all levels is given below.
Denote by \(q_z(A)\) the quadratic polynomial of label \(z\)
evaluated on \(J(A)\). Then
\[
 |h_m(A)-q_{z_m}(A)|
 \le K C_m\exp[-\sigma_m d_m/(2B_m+1)]\,\|z_m\|_1.             \tag{2}
\]
Here and below \(K\) can be fixed independently of \(N,p,m\).

To prove (2), on a neighborhood of the flat output all flags vanish
since the lattice is finite and \(\theta_m>0\). The only admissible
inventory is empty. All masks are one, and the ratio \(D_m/R_m\)
is exactly the constant coordinate plus the scaled section of the
core plus the sum of regular terms. The forced insertion sum vanishes.
The core is a pure quadratic label, since all non-unit labels at this
grade are of bidegree \((4,2)\) by the SU(2) color argument in R552af,
without taking the signed average. For the radial test `Hol.testLinks`
with parameter \(h\) the log on the entire torus equals
\(h^2 X A\operatorname{lift}(x)\) on each direction, since the
connection along a link is constant in that direction. On the
stencil this is precisely \(s=h^2/\theta_m\) above. The fourth
Taylor coefficient in \(h\) of the scaled core is
\(\theta_m^{-2}q_{z_m}(A)\) by `Projects`. The second coefficient
in \(s\) is thus \(q_{z_m}(A)\). This coefficient identification
uses smoothness at zero, so equality along positive \(s\) suffices.

Each regular term supported entirely inside the radius uses that same
chart and is nonwrapping. Its coefficient vanishes by `PiVanish`.
For every other support, `origin` puts zero in it and it reaches
beyond \(d_m\). A connected union of \(k\) radius-\(B_m\) balls has
diameter at most \(k(2B_m+1)\) in torus max-distance. Indeed the
center graph joining balls at distance at most one is connected.
Follow a simple path through it, counting at most \(2B_m\) within
each ball and one between consecutive balls. Thus the cover number
is at least \(d_m/(2B_m+1)\). The direction \(W\) divided by a
fixed constant satisfies `dirBound`, since the lift has max norm
equal to the separation and the allowed growth power is at least two.
Derivatives along the exponential path are repeated left derivatives
in this direction. On the common healthy interval the bounds through
order two from `supBounds` are summable by `remBound` and `SumBudget`,
so termwise differentiation is legitimate. The exponential mass price
for the remaining supports gives (2). No derivative of a flag boundary
is taken.

### 3. One scalar per level without assuming equivariant presentations

Since \(M_m\) is smooth near the flat field and \(W\) is linear in
\(A\), \(h_m(A)\) is quadratic. The ball restriction uses **both**
endpoints. Under an axis reversal the positive-link base may shift
by one step along that link, but the diagonal entry \(A_{ii}\)
vanishes. Thus the directions transform as the antisymmetric tensor,
including the sign from reversing a link. The margin avoids lift
ambiguity. By invariance of \(M_m\), flips and permutations make
\(h_m(A)=h_m Q(A)\) with a single coefficient \(h_m\). Here \(Q(A)=1\)
on the test sphere. Smoothness for this claim also follows directly
from the last noise in (1), or at \(N\) from the section.

There is a finite frame constant \(K_0\) with
\[
    \|z\|_1\le K_0\sup_A |q_z(A)| .
\]
Indeed every quadratic color invariant is a symmetric array of dot
products between the six antisymmetric entries. Restricting to the
single color \(X\) gives the entire quadratic form of that array.
Polarization on real vectors detects even complex coefficients.
Finite dimensionality now applies. Take a fixed \(\delta>0\) such
that \(K_0\delta\le1/4\) and \(\|Q\|_1\delta\le1/4\) in this frame.
Choose
\[
 d_m=\max\left\{d_{\rm stencil},1,
 \left\lceil\frac{2B_m+1}{\sigma_m}
             \log^+\!\left(\frac{K C_m}{\delta}\right)\right\rceil
                    \right\}.                                  \tag{3}
\]
The constant \(K\) is the direction bound of (2), and
\(\log^+ u=\max(0,\log u)\).

These radii work for **all** \(m\ge r\) once \(p\) is sufficiently
large, independently of \(N\). Put \(\ell_m=\log a_m^{-1}\).
The schedule gives \(B_m=\lceil(\log\widehat\beta_m)^2\rceil\),
\(\widehat\beta_m=\mathrm{bar}+\mathrm{slopeConstant}\,\ell_m\),
\(\sigma_m\ge\sigma_0>0\), and for \(m>0\),
\(\log C_m\le\log L_{m-1}\le\ell_m\) by `logCost`.
Hence \(a_m d_m\to0\). The side in sites is the issued physical
period divided by \(a_m\), proving the radius assertion.

Now (2) gives \(\|z_m\|_1\le 2K_0 |h_m|\). In particular all
\(h_m\ne0\). At the endpoints
\[
 h_N=1,\qquad |h_r-t_{N,p}|\le\tfrac14 |t_{N,p}|,\qquad
 t_{N,p}=1/\alpha_{N,p}.                                       \tag{4}
\]
The first equality is the exact bare section. At the reference
level `reads` gives \(x_r=T.\mathrm{terminal}(Q)\), whose core is
\(t_{N,p} Q\) by the signed symmetry of the **terminal** map. Only
the latter endpoint needs the relative error factor in (4).
Enlarging \(d_r\) permits an arbitrarily small fixed error if
the fitting period is correspondingly large.

### 4. An exact centered response for (1)

Use one \(A\) on the sphere throughout. Include the auxiliary tag
\(\lambda\) explicitly in the posterior at \(V=1\), with joint density
proportional to
\[
 R_{m+1}(U)\,\mathrm{likelihood}(U,\lambda)
   \prod_e\exp[-\rho_m(1-\tau(P_e^{-1}))],
 \quad \rho_m=\beta_{m+1}\,\mathrm{kernel.penalty}.
\]
Here \(P_e\) denotes the predicted group element given \(U,\lambda\),
not the transition density. Write \(\mathbb E_0\) for this joint
probability at the level in question. For matrix arguments use
\(\tau(B)=\operatorname{ReTr}(B)/2\). Define two real scores
\[
 S_m=\rho_m\sum_e\tau(W_e P_e^{-1}),\qquad
 J_m=\rho_m\sum_e\tau(W_e^2 P_e^{-1}).                            \tag{5}
\]
The directions are in the fundamental matrix realization.
The expressions are the first and second log derivatives of the
noise weight. Differentiate the exponential at fixed predictions,
including all distinct-link terms in \(S_m^2\). The minus sign in
the quadratic cost is already in \(W_e^2=-|W_e|^2 I\) in quaternion
norm. No tag predictors are differentiated. For fixed regulator
the two derivatives are bounded by finite constants times a bounded
noise factor, uniformly in the tags and inputs. Differentiation of
both integrals in (1) is justified.

Set \(\widehat M_{m+1}=(M_{m+1}-M_{m+1}(1))/h_{m+1}\).
With bilinear covariance put
\[
 \begin{split}
  \kappa_m&=\tfrac12\operatorname{Cov}_0
    \big(\widehat M_{m+1},\ (S_m-\mathbb E_0 S_m)^2+J_m\big),\\
  h_m&=L_m^4\kappa_m h_{m+1}.                                   \tag{6}
 \end{split}
\]
Indeed the second derivative of the ratio for a fixed input mark
\(F\) is \(\operatorname{Cov}_0(F,S_m^2+J_m)
-2\mathbb E_0 S_m\operatorname{Cov}_0(F,S_m)\).
Constants in either variable disappear. Division by \(h_{m+1}\)
is justified by Section 3. Equivalently normalize the posterior
function recursively to unit radial response starting at \(N\),
subtracting its flat value at each step. The unknown terminal
coefficient is never needed as an input. The mark in (6) retains
all forced and regular contributions at \(U\). Only the score is
restricted to a finite set of output bonds. The flat output pins
elsewhere, the whole input measure and the full mark still enter.

### 5. Which bound would decide the clipping test?

No individual step error accumulates. Telescope the **exact**
responses (6), then use the endpoint comparison (4). For
\(b=\max(1,\beta_N)\) and \(R\) as in R552af,
\[
 \begin{split}
  {\cal D}_{N,p}&=b\theta_N^2\prod_{m=r}^{N-1} L_m^2|\kappa_m|,\\
  \frac{3}{4a_r^2{\cal D}_{N,p}}&\le R
                         \le \frac{5}{4a_r^2{\cal D}_{N,p}} .     \tag{7}
 \end{split}
\]
Indeed \(a_N^2|h_r|=a_r^2\prod L_m^2|\kappa_m|\).
Consequently the necessary scalar condition for clipping in R552af
is equivalent to
\[
    \liminf_k\liminf_{N\to\infty}{\cal D}_{N,p_k}>0.               \tag{8}
\]
Failure of (8) forces divergence of the iterated **upper** absolute
moment. A stronger sufficient condition forcing the iterated lower
moment to diverge is, at each sufficiently large fixed issued period,
\[
  \limsup_{N\to\infty}
    \frac{\sum_{m=r}^{N-1}\log|\kappa_m(N,p)|}
         {\sum_{m=r}^{N-1}\log L_m}<-2 .                         \tag{9}
\]
In fact \(b\theta_N^2\) lies between fixed positive multiples of
\(\exp(2(\log\log\widehat\beta_N)^2)\) by `Conv.band` and `delayed`.
Its logarithm is \(o(\ell_N)\). The denominator of (9) is
\(\ell_N-\ell_r\). The strictly negative excess then implies
\({\cal D}_{N,p}\to0\). A bound by \(L_m^{-2-\epsilon}\) at
all large \(m\), with the earlier product bounded at fixed period
uniformly in cutoff, would suffice. The average in (9) allows
occasional losses. At exponent exactly two the subleading factors
matter. No uniform passage in \(p\) at a single diagonal cutoff
has been used.

### 6. Controls and source readings

The bounds on columns alone do not furnish (9). As an algebra check,
allow a two-coordinate model with the prescribed unit multiplier
\(L_m^4\) at each downward step, quadratic multiplier \(L_m^\nu\),
and column costs at least one. The coordinate inequalities `front`
and `back` both hold for \(0\le\nu\le4\), as do linearity and unit
transport. Taking the core itself for the measured scalar gives
\(\kappa_m=L_m^{\nu-4}\). Both \(\nu=1\) and \(\nu=3\) have
diverging point scale since the monitor grows subpolynomially, yet
they give opposite outcomes for (8). This tests the inference from
the **coordinate inequalities alone**. It does not implement the
Wilson density recursion or the source theorem. In particular the
inverse-ball estimate in `Work/D01` points in the other direction.

For a check on (6), a mark independent of \(U\) gives zero response.
A constant added to an arbitrary input changes neither covariance
nor output derivative. Replacing the quadratic score by a sum of
one-bond score squares omits the interference between different
output bonds. Estimating only the response at a typical unpinned
coarse field also changes the posterior in (6).

Use R552af (`d96bb3d21`) for the quadratic coordinate, trace
representative and absolute-moment test. The following additional
readings are from `OpenAI-YM-20261104` in `S`. The formulas above
record the relevant output.

```sh
V=c1bb5a5566b2bad9d593980d470439f815895317
git -C "$S" show "$V:lean/YM/Source/Insertion.lean"|cat -n|sed -n '35,68p'
git -C "$S" show "$V:lean/YM/Source/Local.lean"|cat -n|sed -n '66,76p'
git -C "$S" show "$V:lean/YM/Source/Construction.lean"|cat -n|sed -n '44,54p'
git -C "$S" show "$V:lean/YM/Labels/Reference.lean"|cat -n|sed -n '118,129p'
git -C "$S" show "$V:lean/YM/Lattice/Site.lean"|cat -n|sed -n '48,54p;77,85p'
git -C "$S" show "$V:lean/YM/Lattice/Support.lean"|cat -n|sed -n '41,53p;68,78p'
git -C "$S" show "$V:lean/YM/Lattice/Scale.lean"|cat -n|sed -n '108,118p'
git -C "$S" show "$V:lean/YM/RG/History.lean"|cat -n|sed -n '70,75p;88,109p;204,217p'
git -C "$S" show "$V:lean/YM/RG/History.lean"|cat -n|sed -n '111,119p;132,149p;225,230p'
git -C "$S" show "$V:lean/YM/RG/History.lean"|cat -n|sed -n '154,171p'
git -C "$S" show "$V:lean/YM/RG/Masks.lean"|cat -n|sed -n '35,42p;71,76p'
git -C "$S" show "$V:lean/YM/RG/Masks.lean"|cat -n|sed -n '142,145p;155,167p'
git -C "$S" show "$V:lean/YM/RG/Activities.lean"|cat -n|sed -n '41,61p'
git -C "$S" show "$V:lean/YM/RG/Activities.lean"|cat -n|sed -n '111,118p;129,147p'
git -C "$S" show "$V:lean/YM/RG/Block.lean"|cat -n|sed -n '44,49p;63,74p;109,120p'
git -C "$S" show "$V:lean/YM/Gauge/MatrixGroup.lean"|cat -n|sed -n '110,120p'
git -C "$S" show "$V:lean/YM/Work/D01.lean"|cat -n|sed -n '34,38p;91,96p'
```

In particular Insertion lines 48–68 define the density, nonwrapping
condition and regular mass budget. Reference lines 123–128 remove
column zero. Local lines 68–73 use the lifted radial test. Support
lines 41–78 and Masks lines 142–167 supply the diameter and derivative
prices. Activities lines 114–116 and 135–147 give the no-flag rule.
History lines 70–75, 88–119, 132–149, 204–217 and 225–230 identify
the threshold, block symmetry and unmarked law. Block lines 44–74
and MatrixGroup line 116 fix the sign and noise normalization.
D01 lines 92–94 concern the inverse map.

## Not done / not checked

**GAP:** No verified estimate of (9) or decision of (8) for the
running law. The response is at a fully pinned output. Neither
(6) nor a failure of the raw clipping premise determines a spectral
edge or rules out a bounded conditional probe. No assumption of
positive covariance, factorization over tags or typical flat fields.

## Resume here

Check the relative error in (2)–(4), then analyze the signed covariance
in (6) for a single step. Seek a bound uniform in history length on the
response to the normalized marked section plus the full remainders.
In a linear Gaussian control the key question is the size of the
induced fine curvature per unit coarse curvature. Test that exponent
before absorbing fluctuations and exceptional terms.
