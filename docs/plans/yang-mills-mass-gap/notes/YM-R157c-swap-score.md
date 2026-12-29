# YM-R157c. Signed endpoint scores for the Wilson thermal contrast

## Result

For ordinary SU(2) Wilson theory fix even \(m\ge4\), spatial sides
\(2m,2m,2m\), and the same Wilson coupling for periods \(m\) and \(2m\). The derivative of the thermal
contrast splits into a common endpoint score and a swap-odd score.
A triangular transport that freezes the pairing probabilities in each
divergence equation gives orthogonal row increments and a signed
response on the actual histories. We also give a frozen-coupling test
and a local transfer control. No small bound at the issued coupling
follows from these reductions.

**Evidence.** Paper deductions checked within the gauntlet. Source
claims for the Wilson transfer and native attachment in
[YM-R13](YM-R13-replica-swap.md) and [YM-R157](YM-R157-signed-wilson-action.md).
No Lean replay, Wilson simulation, or physical seed.

## 1. The common law and odd score

Let \(A_\beta=T_\beta^{m/2}\) denote the positive symmetric half-period
kernel, with spatial half weights and integrated time links. On four
endpoint variables \((x,y,x',y')\) with product Haar reference, put
\(a=A_\beta(x,y)A_\beta(x',y')\), \(b=A_\beta(x,y')A_\beta(x',y)\),
and \(p_+=a^2/Z_m^2,\ p_-=b^2/Z_m^2\). The swap
\(\sigma:y\leftrightarrow y'\) exchanges these densities. Write
\[
 \pi=(p_++p_-)/2,\quad L=\log(a/b),\quad M=\tanh L,\quad
 F=\operatorname{sech}L,\quad H=\mathbb E_\pi F=e^{-K_m}.
\]
This is the actual two-ring endpoint experiment of YM-R13.
If \(U(x,y)=-\partial_\beta\log A_\beta(x,y)\), then \(U\) is the
conditional half-strip action at fixed endpoints, including both
magnetic half weights. Put \(B=-\partial_\beta L\). It is the four-term
mixed difference of \(U\); single-endpoint additions cancel.

For a smooth endpoint velocity \(v\) commuting with \(\sigma\), define
\[
 s_v=\partial_\beta\log\pi+\operatorname{div}_\pi v,\qquad
 b_v=B-vL,\qquad \mathcal J(v)=\mathbb E_\pi[s_v^2+F^2b_v^2].
\]
The divergence is relative to the indicated density and Haar.
Integration by parts and \((\partial_\beta+v)F=MFb_v\) give
\[
           H K_m'=-\mathbb E_\pi[(F-H)s_v+MFb_v].                \tag{1}
\]
The derivative is the signed ordinary-box action difference from
YM-R157. Since \(\operatorname{Var}_\pi F+\mathbb E_\pi M^2=1-H^2\),
Cauchy–Schwarz yields
\[
                |(\arccos H)'|\le\sqrt{\mathcal J(v)}.           \tag{2}
\]
Apply (2) first to \(\arccos((1-\eta)H)\) and let \(\eta\downarrow0\)
to integrate through \(H=1\). Starting at zero coupling, a bound
of \(0.34\) on the integrated right side suffices for \(K_m<0.061\),
since \(\cos(0.34)\ge1-0.34^2/2>1-.061+.061^2/2\ge e^{-.061}\).
One can instead start at a verified finite cost and pay its initial
angle. Formula (1) permits a directed bound.

The transported score \(r_+=\partial_\beta\log p_+
+\operatorname{div}_{p_+}v\) equals \(s_v-(1-M)b_v\). Its swap equals
\(s_v+(1+M)b_v\). Averaging their squared norms with weights \(1+M,1-M\)
gives \(\mathbb E_{p_+}r_+^2=\mathcal J(v)\).
For a repeated one-slice velocity this is twice the transported
two-endpoint Fisher cost. Under \(p_+\), the conditional mean of \(b/a\) given \((x,y)\) is
\(A_\beta^3(x,y)/(Z_m A_\beta(x,y))\). Dividing by \(H\) and subtracting
one recovers the normalized kernel quotient of
[YM-R160](YM-R160-moving-slices.md) and its R160b response formula.
The extra freedom is a coupled swap-equivariant velocity.

One can set \(s_v=0\) by solving \(\Delta u=-\partial_\beta\pi\) at zero
Haar mean on the compact product group, with
\(\Delta=\operatorname{div}\nabla\), and taking \(v=\nabla u/\pi\).
The solution respects swap and endpoint gauge isometries. This shifts
the cost to \(B-vL\); it gives neither a local field nor a small cost.
Solving separate equations for \(p_+\) and \(p_-\) would lose the
common equivariance in (1).

## 2. Frozen-prior row transport and the signed remainder

Order the endpoints in groups whose prefixes are preserved by \(\sigma\).
One choice reveals \(x,x'\) first and then the links of \(y,y'\) in
simultaneously swapped pairs. Give a sign \(z=\pm1\) fair prior and
sample the complete record from \(p_z\). Let \(f_{zi}\) be the
conditional row density at prefix \(i-1\), and let
\[
 L_i=\tfrac12\log(p_+^{\le i}/p_-^{\le i}),\quad
 M_i=\tanh L_i,\quad F_i=\operatorname{sech}L_i,\quad
 q_z=(1+zM_{i-1})/2 .
\]
Thus \(L_0=0\), and \(q_z\) is the actual prior on the current row.
Write \(D_{<i}=\partial_\beta+v_{<i}\) for differentiation along the
previous row velocities. At a fixed prefix, solve
\[
  \operatorname{div}_i[(q_+ f_{+i}+q_- f_{-i})v_i]
                  =-\sum_z q_z D_{<i} f_{zi}.                   \tag{3}
\]
No derivative is taken of \(q_z\) in this divergence equation. Its right
side integrates to zero, by normalization of each row at the current
prefix. The zero-mean Haar Poisson solution after division by the row
mixture is smooth and equivariant. This follows recursively, since
swapping a prefix exchanges the two densities and their prior weights
and is an isometry of the row group. Equivariance also follows by
averaging the solution with its swap.

Write \(D_{\le i}=D_{<i}+v_i\) and
\(d_i=D_{\le i}\log(f_{+i}/f_{-i})/2\).
The transported conditional score for branch \(z\) is
\[
       r_{zi}=D_{\le i}\log f_{zi}+\operatorname{div}_i v_i
                   =(z-M_i)d_i .
\]
Indeed the two scores differ by \(2d_i\), and (3) makes their posterior
average at the new row zero. Their means given the sign and the
preceding prefix are also zero by branch normalization. The sum of
the row scores is the full transported branch score. Orthogonality
of these martingale increments therefore gives the exact cost
\[
                   \mathcal J(v)=\sum_i \mathbb E_\pi F_i^2 d_i^2 .
                                                                    \tag{4}
\]
This is a different trial from transporting the evolving mixture
exactly. In particular it need not have \(s_v=0\). The \(d_i\) depend
on the earlier velocities and the **full** current prefix.
Equation (4) does not bound them by a marginal single-link response.

There is a signed test with its discarded energy accounted for.
Let \(C_i\) be the Hellinger affinity of the two remaining suffix laws
given prefix \(i\), with \(C_0=H\) and \(C_{\rm end}=1\). Under the
actual signed experiment, the conditional expectation of
\(\exp(-z L_{\rm end})\) given \(z\) and prefix \(i\) is
\(W_i=\exp(-z L_i)C_i\). This is a martingale with initial value \(H\)
and terminal second moment one. At each prefix \(i\), resolve its
increment in the conditional orthonormal basis \(1,(z-M_i)/F_i\).
The two coefficients are \(U_i\) and \(-\theta_i\), with
\[
\begin{split}
 U_i&=F_i C_i-(1-M_iM_{i-1})C_{i-1}/F_{i-1},\\
 \theta_i&=M_i C_i-F_i M_{i-1}C_{i-1}/F_{i-1}.
\end{split}
\]
The coefficient formulas follow by writing
\(\exp(-zL)=(1-z\tanh L)/\operatorname{sech} L\).
Pair the martingale increments of \(W\) with the transported score
increments in (1), or differentiate the Hellinger affinity against
\(r_+\) and average the two signs. The result is
\[
        H K_m'=\sum_i\mathbb E_\pi F_i d_i\theta_i,\qquad
        \sum_i\mathbb E_\pi(U_i^2+\theta_i^2)=1-H^2 .              \tag{5}
\]
Branch-plus normalization gives
\(\mathbb E_\pi[F_i^2 d_i\mid\text{prefix }i-1]=0\), since
\((1+M_i)(1-M_i)=F_i^2\). One can thus subtract any predictable
multiple of \(F_i\) from \(\theta_i\) in (5), with no change to the
signed response. The least squared row energy after predictable subtraction
uses the coefficient \(\mathbb E_\pi[F_i\theta_i\mid\text{prefix}]/
\mathbb E_\pi[F_i^2\mid\text{prefix}]\); the denominator is positive.
A sufficient quantitative route is to bound the
resulting row pairings on a common parameter interval. Dropping the
sign gives (2)–(4) as a fallback.

A separate auxiliary path \(Q_{\rm reset}\) uses the arithmetic mean
\((f_{+i}+f_{-i})/2\) at each row and uses no carried pairing prior.
If \(\delta_i=\log(f_{+i}/f_{-i})/2\) is the untransported row increment,
multiplication of the conditional densities gives
\[
 H=\mathbb E_{Q_{\rm reset}}\prod_i\operatorname{sech}\delta_i,
 \qquad
 K_m\le\sum_i\mathbb E_{Q_{\rm reset}}\log\cosh\delta_i
                         \le\tfrac12\sum_i\mathbb E_{Q_{\rm reset}}\delta_i^2 .
\]
This is an auxiliary-law sufficient test by Jensen. The scores and
pairings (4)–(5) still use the actual mixture histories. A bound computed
under the ordinary joined law has a different direction: its relative
entropy to \(Q_{\rm reset}\) is \(K_m-\mathbb E_{\rm joined}
\sum_i\log\cosh\delta_i\).

## 3. A bounded readout at fixed coupling

In the observed direct law \(p_+\),
\[
          1-e^{-K_m}=\mathbb E_{p_+}\tanh(L/2).                  \tag{6}
\]
An odd readout under \(p_+\) integrates against \(M\) under \(\pi\),
and \(M\tanh(L/2)=1-F\). Its variance is at most \(1-e^{-K_m}\),
since its square is swap even and
\(\tanh^2(L/2)=(1-F)/(1+F)\le1-F\).
Average absolute error \(\delta\) in an approximation to \(L\)
costs at most \(\delta/2\) in (6). An unbiased estimate conditional
on the observed endpoints has plug-in bias at most its mean
conditional variance divided by \(6\sqrt3\), by the second derivative
of \(z\mapsto\tanh(z/2)\).

At frozen endpoints the endpoint-only magnetic weights cancel from
\(L\). Write the remaining half-strip log weight as \(I+\ell_x+r_y\)
on common interior variables; the first and last temporal plaquettes
are distinct because its width is at least two. Let \(X=\ell_{x'}-\ell_x\)
and let \(Q_{u,z}\) have log weight \(I+\ell_x+uX+r_z\). Then
\[
          L=\int_0^1 [\mathbb E_{Q_{u,y'}}X-\mathbb E_{Q_{u,y}}X]\,du
                                                                    \tag{7}
\]
by differentiating the pinned log normalizers. \(X\) uses only faces
touching the first endpoint. The two laws have the same interpolated
left boundary. A uniform \(u\) and a fair draw of one branch with
signed factor two give an unbiased row for \(L\) under exact
conditional equilibrium generation.

[YM-R28](YM-R28-boundary-covariance.md) already gives
\(1-e^{-K_m}\le\mathbb E_{p_+}L/2\) and a mixed force-covariance
interpolation. Equation (7) uses a signed first moment instead.
The compact Gibbs derivative in the OAIMATH audit can be used for
its formalization. These identities give neither a conditional
sampler nor a bound on the actual directed row.

## 4. Why a modewise slope bound misses the active band

Normalize the transfer by its largest eigenvalue and write \(a_i\) for
the resulting eigenvalues, \(r_i=a_i^m\), \(S=\sum_{i>0}r_i\) and
\(S_2=\sum_{i>0}r_i^2\). The index zero is the vacuum. For a
positive eigenvalue let \(v_i\) be the diagonal of the derivative
of the normalized transfer in an instantaneous eigenbasis, divided
by \(a_i\). Trace differentiation, without differentiating
eigenvectors, gives
\[
 \frac{K_m'}{2m}=\sum_{i>0}r_i v_i
         \left[\frac1{1+S}-\frac{r_i}{1+S_2}\right].             \tag{8}
\]
Null eigenvalues contribute zero for \(m\ge2\). Near a small contrast,
\(S\le e^{K_m}-1\) and the brackets are between \(1-2S\) and 1.
When the brackets are nonnegative, a modewise estimate \((v_i)_+\le C(-\log a_i)\) would pay the
positive derivative by \(2C\sum_{i>0}r_i\log(1/r_i)\). Controlling
the mass \(S\) alone does not bound this logarithmic moment.
A fractional-time trace on the same spatial box can bound it via
\(r\log(1/r)\le r^\alpha/[e(1-\alpha)]\), \(0<\alpha<1\).
A bound on a smaller cube is a different input.

For an explicit control, put one Ising species per coordinate axis
on a periodic four-dimensional rectangular grid. Each species
interacts only along its own axis, with unequal-neighbor energy \(c>0\)
and equal-neighbor energy zero. Exchanging axes also exchanges species.
Each line has a positive two-by-two transfer with subleading ratio
\(\rho=\tanh(c\beta/2)\). In the two thermal boxes all spatial
line contributions cancel because their numbers scale exactly with
the time period. Thus, with \(V=(2m)^3\),
\[
  K_m=V\phi(\rho^m),\qquad
  \phi(r)=2\log(1+r)-\log(1+r^2).
\]
Fix a positive active level \(\kappa\). At \(K_m(\beta_m)=\kappa\),
\(r=\rho^m=\kappa/(2V)+O(V^{-2})\). If \(u=-\log r\), then
\(u=3\log m+O(1)\) and
\(\beta_m=c^{-1}[\log m-\log\log m+O(1)]\). Differentiating,
\[
 K_m'(\beta_m)=V\phi'(r)r\,cm\sinh(u/m)
                        \sim 3c\kappa\log m .
\]
Every normalized nonzero excited eigenvalue of the time transfer is
\(\rho^k\), with multiplicity. Its coupling slope divided by its
excitation energy is \(c\sinh(-\log\rho)/(-\log\rho)\to c\).
The short thermal energy moment still grows as \(\log m\).
This model has local bounded prices and axis symmetry. Its degrees
of freedom are spin lines, with no claim about the SU(2) Wilson
dynamics or a matched continuum limit. It rules out a uniform
active-band bound from the displayed general inputs alone.

## Resume here

For the actual Wilson law, either bound the signed row sum (5) or give
an integrated budget for (4) with its actual histories, before
invoking the native attachment in YM-R138b. The frozen-coupling row
(7) is a separate conditional prediction test. A finite passing
example would still need frequency at the issued physical scale.
The [Gaussian four-cut test](YM-R157d-gaussian-four-cut.md) isolates a
different positive prediction discrepancy at fixed coupling.
