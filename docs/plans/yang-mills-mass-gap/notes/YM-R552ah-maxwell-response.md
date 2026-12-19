# YM-R552ah. Full-depth response in a linear Maxwell control

## Result

For the free noncompact four-dimensional Maxwell law with the linear
connector and output noise specified below, the conditional mean fine
curl at a site responds to an output of unit Euclidean norm at order
\(D^{-2}/\beta_N\), with \(D\) the product of block lengths. Both
bounds are uniform in depth and large periods at fixed reference level.
The upper bound applies to the radial test of R552ag and yields a
quadratic coefficient of order at most \(D^{-4}\) before grade rescaling.
No interacting estimate follows from Gaussian conditioning alone.

## Labels

**Conjectured** for these paper deductions pending review.
**Source-claims** for the November definitions and R552af–ag interfaces.
No measurement or formal verification.

## Evidence

### 1. Model and quotient

Fix reference level \(r<N\). Let \(n=n_r\) denote the side of its
periodic four-dimensional lattice, \(D_m=\prod_{j=r}^{m-1} L_j\),
\(D=D_N\), and side \(n_m=nD_m\) at level \(m\).
Use the November odd \(L_j\ge3\), \(J_{j+1}\ge4\),
\(J_{j+1}\le J_r+j+1-r\), and the coupling band of R552ag.
There are three real colors with independent identical copies.
Take positive-link variables modulo gradients and harmonic constants
on every torus. Orthogonal representatives are transverse on nonzero
modes and zero at the zero mode. Write \(\Pi_m\) for this projection.
This explicitly removes the torus zero modes. At \(N\) the free
density on the representatives is proportional to
\[
           \exp[-\tfrac12\beta_N\|dA_N\|_2^2],
\]
with counting norms and one forward curl per unordered pair.

At step \(j+1\to j\) take a weighted average \(B_j\) of straight
length-\(L_j\) line sums starting at \(L_j x+z\) in direction \(i\).
The displacement law is the sum of \(J_{j+1}\) independent uniform
centered \(L_j\)-box points in four dimensions. Set
\[
 A_j=\Pi_j(B_j A_{j+1}+\eta_j),\qquad
 \eta_j\sim{\cal N}(0,\rho_j^{-1}I),\qquad
 \rho_j=\beta_{j+1}\,\mathrm{kernel.penalty}>0 .                  \tag{1}
\]
All noises are independent of one another and the fine field. At
fixed \(r\) the coupling band bounds \(\rho_r\) above and below,
and bounds all \(\rho_j,\beta_N\) below by a positive constant.

Here is the connection to the fundamental SU(2) source. At the flat
field the axial chord tests hold strictly. With the center fixed, the
frame minimizing the score is uniquely constant there, since the
costs include every pair. Its frame Hessian is positive definite
on that slice, being proportional to the complete graph quadratic
difference sum. The implicit function theorem and compactness give
a smooth minimizing branch nearby at each finite shape. The best
predictor is likewise interior and nondegenerate at identity and
has first variation equal to the weighted mean of the connector
variations, by the quadratic cost \(1-\tau(\exp X)=|X|^2/2+
O(|X|^4)\) in quaternion units. The frame terms on a connector
enter as a difference of endpoint frame variations. Their weighted
sum is a coarse gradient since the same displacement weights apply
at both endpoints and in every direction. The remaining term is
\(B_j\) on the fine variations. The same quadratic cost in the
noise gives (1) as a Gaussian choice. This motivates a separate
linear law. We make no interchange of this local differentiation
with a full Wilson integral or its limits.

A fine gradient goes to a coarse gradient by telescoping, and a
constant goes to a constant. Therefore intermediate projections
can be omitted when computing the final projected output. Conditioning
below always observes \(A_r\) alone, integrating all intermediate
fields. This is a quotient model, with no information from observing
longitudinal outputs.

### 2. The collapsed multiplier

Use Fourier coefficients normalized by the number of sites, with
synthesis waves \(e^{ik\cdot x}\). Put \(g_i(k)=e^{ik_i}-1\),
\(\lambda(k)=|g(k)|^2\), and \(\Pi(k)=I-gg^*/\lambda\) for
\(k\ne0\). The curl multiplier \(C(k)v=g(k)\wedge v\) satisfies
\(C^* C=\lambda\Pi\). Thus the fine coefficient covariance is
\((nD)^{-4}\beta_N^{-1}\Pi(k)/\lambda(k)\).
Use Hermitian covariance, with conjugate frequencies paired for
real fields. All calculations can equivalently be made on the
corresponding sine and cosine coordinates.

For \(q\) on the reference torus, use fine aliases \(Dk=q\)
modulo \(2\pi\). Take principal representatives in
\([-\pi,\pi)^4\), writing \(k=(q+2\pi l)/D\).
For each fine input wave its full unprojected multiplier at the
reference level is
\[
 \begin{split}
 B(k)&=w(k)\operatorname{diag}_i\left(\sum_{s=0}^{D-1}e^{isk_i}\right),\\
 w(k)&=\prod_{j=r}^{N-1}\prod_{i=1}^4
      u_{L_j}((D/D_{j+1}) k_i)^{J_{j+1}},\\
 u_L(t)&=\frac1L\sum_{s=-(L-1)/2}^{(L-1)/2}e^{ist}
             =\frac{\sin(Lt/2)}{L\sin(t/2)} .                    \tag{2}
 \end{split}
\]
Read removable singularities by continuity. This follows by
multiplying the weighted line responses at the successively
rescaled frequencies. The line sums concatenate by mixed radix.
Four factors of the centered average at every level telescope
exactly to \(u_D(k_i)^4\) for each axis. All remaining factors
have modulus at most one. Thus for an absolute \(C\)
\[
 \|B(k)\|\le D |w(k)|,\qquad
 |w(k)|\le C\prod_{i=1}^4(1+|l_i|)^{-4},\qquad
 \sqrt{\lambda(k)}\ge c |q+2\pi l|/D .                           \tag{3}
\]
Use \(|\sin(k_i/2)|\ge |k_i|/\pi\) on the principal interval.
All constants here are independent of how often the number of
averages changes. For \(q\) near zero and \(l\ne0\), at least
one of these fourfold factors additionally gives \(O(|q|^4)\)
in the bound on \(|w|\), since
\(|\sin(D k_i/2)|=|\sin(q_i/2)|\).

### 3. Conditional response upper bound

Write \(\Gamma(q)=n^4\operatorname{Cov}(\widehat A_r(q))\) on
the transverse subspace at \(q\ne0\). It is diagonal in momentum
in the sense that distinct Fourier modes have zero Hermitian cross
covariance. Each input mode enters just one output momentum and
the noises are independent. The final noise gives
\(\Gamma(q)\succeq\rho_r^{-1} I\). It is essential to retain
this positive term in the argument. Given \(A_r=V\) in the quotient,
linear regression gives
\[
 \begin{split}
  \mathbb E[dA_N(x)\mid V]&=\sum_{q\ne0} T_x(q)\widehat V(q),\\
  T_x(q)&=\frac{D^{-4}}{\beta_N}
  \sum_{Dk=q} e^{ik\cdot x}
   \frac{C(k)\Pi(k)B(k)^*\Pi(q)}{\lambda(k)}\,\Gamma(q)^{-1}.
                                                                    \tag{4}
 \end{split}
\]
This follows by subtracting the right side and checking zero covariance
with every observed mode. Joint Gaussianity then gives independence.
The real conjugacy relations ensure a real output. The factor \(D^{-4}\)
is the ratio of the two inverse site counts. There is no extra factor
from sampling a wave at coarse sites with this Fourier convention.

From (3) the sum of the operator norms preceding the inverse in (4)
is at most \(C D^2/|q|\), since the nonprincipal aliases are absolutely
summable and the principal one costs at most \(C D^2/|q|\).
Consequently
\[
 \sup_x |\mathbb E[dA_N(x)\mid V]|
       \le C\,\frac{\rho_r}{\beta_N D^2}\|V\|_2 .                 \tag{5}
\]
Indeed \(\sum_{q\ne0}|q|^{-2}\le C n^4\) by counting lattice
shells in four dimensions, while
\(\sum|\widehat V(q)|^2=n^{-4}\|V\|_2^2\) by Parseval. Apply
Cauchy–Schwarz. Projection of an arbitrary test onto the observed
subspace can only reduce its counting norm.

### 4. Matching order as an operator bound

For all sufficiently large \(n\), uniformly in \(N>r\),
\[
  \sup_{\|V\|_2\le1} |\mathbb E[dA_N(0)\mid V]|
                          \ge \frac{c_r}{\beta_N D^2}.           \tag{6}
\]
This lower bound allows the maximizing test to vary. We give the
details to distinguish sharpness of (5) from saturation on a specific
radial test.

First, for \(k=q/D\) the product \(w(k)\) stays above \(1/2\)
when \(|q|\) is sufficiently small depending on \(r\). Indeed
\(0\le1-u_L(t)\le C L^2 t^2\) by averaging \(1-\cos(st)\).
Summing these errors over the repeated factors in (2) costs at most
\[
           C|q|^2\sum_{j=r}^{N-1} J_{j+1} D_j^{-2}
              \le C_r |q|^2
\]
by slow growth of \(J\) and \(D_j\ge3^{j-r}\). This argument uses
only the principal alias. For that alias the diagonal line matrix
divided by \(D\) is \(I+O(|q|)\), directly from the finite sum.
The two unit gradient directions at \(k,q\) differ by \(O(|q|)\),
since both are within this distance of \(i q/|q|\). For any
unit vector transverse at \(q\), multiplication by \(B(k)^*\)
and projection by \(\Pi(k)\) therefore leave norm at least \(cD\).
On this subspace \(C(k)\) multiplies norms by \(\sqrt{\lambda(k)}\).
The principal term before the inverse in (4) thus has minimum
singular value at least \(cD^2/|q|\). The other terms together
have norm at most \(C D^2|q|^4\) by the last observation in
Section 2. Fix a small annulus \(\delta_r<|q|<2\delta_r\) on
which the principal term dominates by at least a factor two.

On this annulus \(\|\Gamma(q)\|\le C_r\). For the original free
input the contribution is bounded by
\[
 \frac{D^{-4}}{\beta_N}
       \sum_{Dk=q}\frac{\|B(k)\|^2}{\lambda(k)}
       \le C/(\beta_N |q|^2)
\]
using (3). For each noise injected at level \(j\), telescope the
shorter product between \(j\) and \(r\). Its contribution is at most
\(C D_j^{-2}/\rho_j\), by (3) with the denominator \(\lambda\)
omitted and \(D_j\) replacing \(D\). At \(j=r\) this is just the
final noise. The sum converges geometrically. It follows that
\(T_0(q)\) has norm at least \(c_r D^{-2}/\beta_N\) throughout
the annulus.

There are at least \(c_r n^4\) such modes for large \(n\).
The squared Hilbert–Schmidt norm of the map in (6) is
\(n^{-4}\sum_{q\ne0}\|T_0(q)\|_{\rm HS}^2\) by unitary Fourier
transformation. Complexifying the real operator preserves that
norm. Its range has dimension at most 18 (six faces and three
colors), so the operator norm is at least the Hilbert–Schmidt
norm divided by \(\sqrt{18}\). This proves (6).

### 5. Radial coefficient and boundary of the control

Use the homogeneous quadratic Taylor term \(q\) of the section
\(D_Q\) in R552af Section 3. On its enclosing fixed rectangular
box the term depends only on the linear fine curls. Indeed any
field of zero curl there is a gradient, by integrating along
paths and interchanging steps across elementary squares. The
quadratic form is invariant under adding such gradients by the
argument in R552af. Therefore \(|q(A)|\le C_q \max |dA|^2\)
on that box by finite dimensionality.

For the fixed reference radial direction \(W\) in R552ag at a
radius (3) fixed once and for all at \(r\), let
\[
 t^{\rm G}_{N,p}
  = D^4\theta_N^{-2}[s^2]\,
       \mathbb E[q(A_N)\mid A_r=s\Pi_r W].
\]
This is an analogue of the full forward radial coefficient.
The conditional covariance is independent of the observation,
so the second coefficient is exactly \(q\) of the conditional
mean for \(V=\Pi_r W\). The counting norm of \(W\) is bounded
at fixed \(r\) independent of period. Equation (5) gives
\[
   |t^{\rm G}_{N,p}|
     \le C_r\frac{\rho_r^2}{\theta_N^2\beta_N^2},\qquad
   a_N^2\max(1,\beta_N)\theta_N^2 |t^{\rm G}_{N,p}|
      \le C'_r a_N^2/\beta_N\longrightarrow0.                   \tag{7}
\]
The last inequality uses the uniform positive lower bound on
\(\beta_N\). Thus the direct Gaussian analogue lies on the small
side of the response threshold, even allowing a zero coefficient.
No inverse map or factorization through nonzero intermediate jets
is needed for this check. Equation (6) asserts sharpness for the
linear curl operator only. It gives no lower bound on \(q\) at
the radial input.

For comparison, the interacting coefficient \(h_r\) of R552ag
is obtained by conditioning on the **full** output through the
chain of true kernels in (1) of that note, and by retaining the
whole section \(D_Q\). In a non-Gaussian law even a quadratic
mark has a contribution from the second derivative of the conditional
covariance. Higher terms, compact holonomies, exceptional branches,
and the status of the zero modes must also be treated. In particular,
a small unconditional Taylor error alone need not be small after
multiplication by \(D^4\). This is a check of the candidate exponent,
with no claim of perturbative closeness.

### 6. Source readings

Use `OpenAI-YM-20261104` in `S` at the following pin, R552ag
(`afa5c3cf5`) Sections 1–5 and R552af Section 3. These source
checks supply the finite definitions in Section 1.

```sh
V=c1bb5a5566b2bad9d593980d470439f815895317
git -C "$S" show "$V:lean/YM/RG/History.lean"|cat -n|sed -n '63,65p;88,94p'
git -C "$S" show "$V:lean/YM/RG/History.lean"|cat -n|sed -n '70,82p;204,210p'
git -C "$S" show "$V:lean/YM/RG/Patch.lean"|cat -n|sed -n '23,39p;49,56p;77,84p;153,169p'
git -C "$S" show "$V:lean/YM/RG/Patch.lean"|cat -n|sed -n '103,116p;142,150p'
git -C "$S" show "$V:lean/YM/RG/Block.lean"|cat -n|sed -n '31,40p;48,49p;63,67p'
git -C "$S" show "$V:lean/YM/Gauge/MatrixGroup.lean"|cat -n|sed -n '115,119p'
git -C "$S" show "$V:lean/YM/RG08/Gaussian/Mean.lean"|cat -n|head -43
```

History lines 63–65, 79–82, 93 and 209 specify the averaging
counts, growth and coupling range. Patch lines 49–55 and 77–84
define the displacement law. Patch lines 103–116, 142–149 and
153–169 and Block lines 31–40 specify frames and prediction.
Block lines 48 and 63–67 and MatrixGroup line 116 give the
noise exponent. Compare RG08 Gaussian Mean lines 13–34 for a
tree-fixed conditional mean setting. No identification with that
operator is assumed in the quotient proof.

## Not done / not checked

**GAP:** No bound on the difference between the Wilson and Gaussian
responses at the required scale. No physical infrared assertion,
noncompact-to-compact comparison or clipping theorem.

## Resume here

Audit the conjugate frequency normalization and the uniform control
of alias sums in (3)–(6). For the interacting problem, isolate the
second response of the conditional fluctuation terms and test
whether a small local non-Gaussian discrepancy could suffice after
the \(D^4\) multiplier. Track the posterior at the actual flat
output, including the other pinned bonds.
