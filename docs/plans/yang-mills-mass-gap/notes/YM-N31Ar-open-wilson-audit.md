# YM-N31Ar. Audit of the finite-time open Wilson band

## Verdict

**REVIEW accept** for the paper formulas and explicit small-\(s\)
remainder of YM-N31 at 6f6d39e3b, conditional on the stated
rectangular open spatial graph and actual physical Wilson transfer.
The two different fundamental-only transfers both have positive
quadratic gap response, while the all-spin result need not.
The larger-\(t\), two-cube negative shift follows by the rotor limit.
No periodic or spatial continuum conclusion follows. The independent
arithmetic source is registered separately, before access to the
primary outputs.

## 1. Isolated spectrum

For the positive Wilson temporal parameter \(t\), the integer-index
Bessel sequence \(I_j(t)\) is log-concave. The Skellam convolution
argument is valid for the doubly infinite sequence with zero-padding
of the one-sided Poisson weights. Each Poisson sequence has
nonnegative contiguous and noncontiguous order-two Toeplitz minors:
the consecutive nonzero ratios are decreasing and the support has
no gaps. The convolution's order-two minors are nonnegative by
Cauchy–Binet on finite truncations, then by passage to the absolute
convolution limit. For \(x=I_2/I_1\), this bounds the subsequent
ratios by \(x\), and \(a_n=I_{n+1}/I_1\le x^n\).
The positive fundamental Wilson mean is strictly below 1 because
the Haar density is strictly positive and the normalized fundamental
character is less than 1 away from the identity. Positivity of
\(I_j\) follows by its positive series.

At each gauge-invariant vertex an odd number of half-integer
incident representations cannot couple to the trivial representation.
The odd-label edges therefore form an even subgraph. Every
cycle has even length on the bipartite spatial graph; hence
the total twice-spin sum of any physical spin network is even.
Its nonzero support has no vertex of degree 1, so if nonempty
it contains a cycle of length at least four. At total twice-spin
sum four the graph has exactly four links with label 1, forming
an elementary square. Its physical intertwiner is unique at
each vertex. This proves that the first band consists of the
orthonormal face characters and that its next complement scores
are at most \(x^6\). The gap from the vacuum eigenvalue 1 to
\(x^4\) is also at least \(x^4(1-x^2)\), since
\(1-x^4=(1-x^2)(1+x^2)\).
A center sign on positive links in direction \(i\) defined by
\((-1)^{\sum_{j<i}r_j}\) at base \(r\) reverses every elementary
face. On the open graph it commutes with the electric transfer
and acts as a scalar on either selected eigenspace. Thus the
Schur complement is even on these eigenspaces. The electric
step is compact since the one-link eigenvalues tend to zero
with factorial decay and there are finitely many links. Its
bounded perturbation sandwiched by its positive square root
remains compact.

## 2. Haar channels and distinct truncations

I checked the matrix entries independently, using the
N30 Haar pairing argument and N30b graph bounds as earlier
pins (072c61500, 46594aa8e). Let \(\phi_f=\chi_f\) and
\(M=\sum_f\chi_f/2\). On the same-face channel, the identity
\(\chi_f^2=1+\chi_{f,2}\) gives squared amplitudes \(1/4\)
for each of vacuum and spin-one face. On edge-disjoint pairs,
the two loop products are independent Haar before taking their
characters, including when they share a vertex. The squared
amplitude is \(1/4\), with all eight nonzero labels equal to 1.
For an edge-sharing pair, couple the common fundamental link
to the scalar representation by Haar integration of its two
occurrences. Its product of traces integrates to one half
of the fused six-edge trace. Multiplication by \(1/2\) from
\(M\) gives amplitude \(1/4\), hence squared norm \(1/16\).
The entire product has squared norm \(1/4\), by independence
of the two remaining paths conditional on the common link.
The spin-one channel on that link has the complementary
squared norm \(3/16\). This sums over all its intertwiners.

Different unordered two-face pairs cannot have the same
nonempty odd-edge support, unless the symmetric difference of
their face sets is a nonzero mod-two face cycle of at most four
faces. A rectangular open cubical complex is contractible,
and any nonempty cycle is the boundary of a nonempty set of
cubes (if no cubes exist, there is no such cycle). Pick an
occupied cube and in each coordinate direction take the two end
faces of its occupied segment in that column. They are six
distinct boundary faces. Therefore no such face cycle of at
most four exists. Among the identical-face intermediate states,
the vacuum coincides for all faces, and the spin-one face
states have different link labels and are orthogonal.

The relative electric eigenvalues from the first band are,
in the same order as the channels in N31,
\[
       x^{-4},\quad w^4,\quad x^4,\quad x^2,\quad x^3w.
\]
With \(\phi(r)=1/2+r/(1-r)\), the vacuum's band resolvent
coefficient is \(\phi(x^{-4})=-\phi(x^4)\).
The vacuum's own log coefficient is \(F\phi_U/4\).
For a face of degree \(d_f\) the band log diagonal is
\[
 {(F-2-d_f)\phi_U\over4}+{\phi_Y\over4}
                +d_f\left({\phi_V\over16}+{3\phi_W\over16}\right).
\]
Its off-diagonal entry vanishes for a disjoint pair because
the vacuum and identical-pair resolvent contributions cancel.
For adjacent faces it equals
\(-\phi_U/4+\phi_V/16+3\phi_W/16\).
Subtracting from the vacuum coefficient proves (2) exactly.
No new assumption about individual phases of a chosen non-Abelian
intertwiner basis is needed for these shared vectors.

In the magnetic exponential of the compressed magnetic operator,
the spin-one channels are absent from both the direct quadratic
term and the return. Set \(\phi_Y=\phi_W=0\) in that calculation.
In the electric compression of the exact magnetic exponential,
the direct contribution of both channels is retained, while
their returns are discarded. Set \(\phi_Y=\phi_W=1/2\).
In both cases the vacuum coefficient is unchanged. This
reproduces both versions of (3).

For any signless graph-Laplacian eigenvalue \(\lambda\in[0,24]\),
the magnetic truncation is positive since
\(\phi_V/\phi_U=(1+x^2)^2/(1+x^4)\le2\), giving a positive
diagonal and positive graph coefficient. In the electric
truncation with \(y=x^2\), multiply the scalar coefficient by
\(16(1-y^2)\) to get \(2-\lambda y+(6+3\lambda)y^2\).
Its discriminant is \(\lambda^2-24\lambda-48\le-48\)
on that interval and its leading coefficient is positive.
This is strict positivity, not just the polynomial's positivity
at sampled points.

For the fixed-index large-\(t\) asymptotics one may use the
one-link angular Haar measure proportional to
\(\sin^2\theta\,e^{t\cos\theta}d\theta\) on \([0,\pi]\).
The normalized spin character is
\(1-n(n+2)\theta^2/6+O_n(\theta^4)\).
Laplace expansion about zero gives
\(E\theta^2=3/t+O(t^{-2})\), \(E\theta^4=O(t^{-2})\),
with exponentially small tail outside any fixed small
neighborhood. Thus \(-\log a_n=n(n+2)/(2t)+O_n(t^{-2})\).
Substitute into the four relative channel ratios to get
\(a_0/t\to 7/120\), \(b/t\to-1/168\).
The one-cube face graph has \(\lambda_{\max}=8\).
The two-cube orbit matrix is
\[
 \begin{pmatrix}4&0&4\\0&8&8\\1&1&8\end{pmatrix}.
\]
Its Perron root exceeds 11, whereas the sign threshold in
the limiting affine matrix is \(49/5\). Hence the two-cube
shift is strictly negative for all sufficiently large \(t\).

## 3. The all-spin fourth-order remainder

For either selected eigenvalue \(z_0\), let \(P\) be its
finite-rank unperturbed projection and \(Q=I-P\). The Schur
factor is \(S=P(T-\alpha)P-PTQ[Q(T-\alpha)Q]^{-1}QTP\).
It is analytic for the given complex disk and real trial
\(\alpha\). At zero the inverse has norm at most
\(4/(3\delta)\) when \(|\alpha-z_0|\le\delta/4\).
On the disk \(|s|\le\delta/(8F)\), the difference from
\(D\) has norm at most \(\delta/4\), so the inverse norm is
at most \(2/\delta\). It follows that
\(\|S-(z_0-\alpha)P\|\le\delta/2\); by the scalar parity all
odd Taylor coefficients vanish. The even Cauchy tail starting
at degree four is bounded on \(|s|\le r/2\) by
\((2\delta/3)(|s|/r)^4\).

The second coefficient at a trial \(\alpha\) has the exact
direct-minus-return formula, with the trial complement inverse.
Its norm is at most \(2F^2/\delta\), and the ordinary
resolvent identity at \(z_0\) and \(\alpha\) gives the stated
Lipschitz constant \(4F^2/(3\delta^2)\).
For \(|\alpha-z_0|\le4F^2s^2/\delta\) this yields
\[
 \|S-[(z_0-\alpha)P+s^2W(z_0)]\|
 \le \left(\frac{8192}{3}+\frac{16}{3}\right)
                                      F^4s^4/\delta^3
 =2736\,F^4s^4/\delta^3 .
\]
The proposed 3000 constant is therefore safe. At
\(|s|\le\delta/(64F)\), proposed upper and lower trial points
have displacement at most
\[
      \left(2+\frac{3000}{4096}\right) F^2s^2/\delta
      <4F^2s^2/\delta\le\delta/1024 .
\]
They stay strictly inside the separated cluster. The Schur
congruence uses a bounded invertible block triangular map and
preserves the positive index, which is finite here. The
complement positive index is fixed throughout the trial range.
Applying the finite-dimensional Hermitian min-max principle to
the Schur factor between the proposed trial endpoints gives
the ordered eigenvalue estimates, including degenerate
coefficients and either the vacuum or first band. No finite
dimension bound on the omitted physical state space is needed.

Division by \(z_0\ge\delta\) and the log estimate add at most
\(3000+16=3016\) to the quartic coefficient in units
\(F^4/\delta^4\). Thus 3100 per eigenvalue and 6200 for the
gap are conservative. This covers the two compressed
operators because their unperturbed spectra are subspaces
of the same electric spectrum and their magnetic perturbations
satisfy the same norm and parity bounds.

Finally the prospective polynomial implementation in N31A
is logically valid: a return path of \(r\) face multiplications
from and to cap \(J\) can reach a twice-spin label at most
\(J+\lfloor r/2\rfloor\), by counting required upward and
downward steps on that link. If a label at least \(J+1\)
occurs, gauge invariance forces total twice-spin on its other
incident links at each endpoint to be at least that label.
The graph is simple and the two sets of other incident links
are disjoint. The asserted electric tail
\(a_{J+1}x^{2(J+1)}\) follows using Bessel ratio monotonicity.
These support arguments do not bound a finite magnetic
contraction at isotropic coupling by themselves.

## Claim boundary

The reviewed result is for finite open spatial rectangles,
fixed positive temporal coupling, and an explicitly small
independent spatial coupling. It distinguishes two tensor
truncation prescriptions that can both report the wrong sign
of the full quadratic gap shift. The full finite-time transfer,
periodic physical seed and continuum limit remain separate.
