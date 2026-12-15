# YM-R479. Exact connection Hessian of the central SU(2) Wilson block

On a closed Cartesian block of side two, integrate its center
links with all boundary edges frozen. We determine the Hessian
at flat boundary of the resulting central action. It has three
finite-dimensional channels, with exact positive formulas for two
and a positive loop bound for all. Faces supported entirely on
the boundary add their own explicit Wilson action.

## Boundary connectors and source space

Orient the \(2d\) varied links out of the unique strict-interior
vertex. Their exterior endpoints are labeled \(a\sigma\) for
direction \(a\) and sign \(\sigma=\pm1\). For distinct axes
\(a,b\), the central plaquette connects \(q_{a\sigma}\) and
\(q_{b\tau}\) by a fixed two-edge boundary path. Each path has a
boundary edge belonging to no other central plaquette. Thus every
connector \(g_{a\sigma,b\tau}\) can be varied independently
through actual boundary links. Its reverse is the inverse.
There are \(2d(d-1)\) central faces. With the Wilson constant
shift omitted, their integral is
\[
 Z(g)=\int\prod_{a,\sigma}dq_{a\sigma}
       \exp\!\left(\beta\sum_{a<b,\sigma,\tau}
       \langle q_{a\sigma}g_{a\sigma,b\tau},q_{b\tau}\rangle\right).
\]
Here \(dq\) is probability Haar on the unit quaternions. Fix
a unit imaginary generator \(J\) acting by right multiplication
and a real orientation-antisymmetric edge source \(\alpha\).
The connector variation is \(g_e=\exp(\theta\alpha_eJ)\).
The action response is \(F=-\log Z(g)\).

Node changes of variables make \(F\) gauge invariant. Its first
derivative at the identity vanishes by simultaneous conjugation.
The Hessian kills edge gradients, so use the orthogonal cycle
space in the ordinary edge-square norm. On \(a<b\) write
\[
 \alpha_{a\sigma,b\tau}
  =A_{ab}+\sigma B_{ab}-\tau B_{ba}+\sigma\tau C_{ab},
\]
where \(A,C\) are antisymmetric. Cycle space means
\(\sum_b A_{ab}=\sum_b B_{ab}=0\) for each axis. The three
sectors have dimensions \(\binom{d-1}{2}\), \(d(d-2)\),
\(\binom d2\) per generator, and the edge norm is four
times the sum of the three coefficient square norms.
Independent flips of each axis sign separate these sectors.
For each \(B\) row permutations of the other axes act on
its zero-sum coordinates. For \(A\), permutation symmetry
and its row sums force the Hessian to be scalar on the
antisymmetric cycle arrays. In an output \(ab\) entry, the
coefficient of a disjoint edge vanishes by swapping that
edge's endpoints. All remaining coefficients are reduced
by the row-sum identities. Conjugation handles the three
generator components.

## Reduction to paired spins

Put \(S_a=q_{a+}+q_{a-}\) and \(D_a=q_{a+}-q_{a-}\).
At flat boundary the exponent is
\(\frac\beta2(|\sum_a S_a|^2-\sum_a|S_a|^2)\).
Use a standard four-dimensional real Gaussian \(G\) to
linearize the first square. Conditional on \(G\) the pairs
are independent with tilted weight
\(\exp(-\beta r^2/2+h r\,v\cdot n)\),
where \(S=rn\), \(v=G/|G|\), \(h=\sqrt\beta |G|\), and
the unweighted radial law of \(r^2/4\) is
\(\operatorname{Beta}(3/2,3/2)\). Given \(S\),
\(D\) is uniform on its perpendicular sphere of radius
\(\sqrt{4-r^2}\). Use \(a=\mathbb E[S\cdot v\mid G]\),
\(\mu_\parallel,\mu_\perp\) for the parallel and single
perpendicular variances of \(D\), and
\(\sigma_\parallel,\sigma_\perp\) for those of \(S\).
The outer average below tilts the Gaussian by the \(d\)-th
power of the pair normalizer.

The first variation is the torque \(\beta\sum_e
\alpha_e\langle q_{\rm in}J,q_{\rm out}\rangle\).
For a cycle source write \(Y=S-av\). The \(A,B,C\) scores
apart from \(\beta\) are their coefficient sums of
\(\langle Y_aJ,Y_b\rangle\),
\(\langle D_aJ,Y_b\rangle\), and
\(\langle D_aJ,D_b\rangle\), respectively.
Conditional cross terms vanish by independence, centering,
and \(\mathbb E[D Y^T\mid G]=0\).
On the \(C\) sector,
\(\mathbb E\langle D_aJ,D_b\rangle^2
=2\mu_\perp(\mu_\parallel+\mu_\perp)\), since \(J\)
exchanges \(v\) and \(Jv\) and preserves their orthogonal
two-plane. Every edge mean of the quadratic source term
is \(a^2/4\). In the \(A\) and \(B\) sectors, restore a
pure gradient before centering. In \(A\) its row
divergence \(r_a^{A}\) adds variance
\(a^2\sigma_\perp\sum_a(r_a^A)^2\), with
\(\sum_a(r_a^A)^2=d\sum_{a<b}A_{ab}^2\) for a gradient.
In \(B\) a constant row adds variance
\(a^2\mu_\perp\sum_a(\sum_b B_{ab})^2\), with this row-sum
square equal to \(d-1\) times the coefficient square sum
for pure gradients. The total Hessian is zero on these
gauge directions. This eliminates the torque cancellation
from the \(A\) and \(B\) final formulas:
\[
 \begin{split}
 \lambda_A&=\tfrac14\beta^2d\,\mathbb E[a^2\sigma_\perp],\\
 \lambda_B&=\tfrac14\beta^2(d-1)\,\mathbb E[a^2\mu_\perp],\\
 \lambda_C&=\tfrac14\,\mathbb E[\beta a^2
                   -2\beta^2\mu_\perp(\mu_\parallel+\mu_\perp)] .
 \end{split}                                                  \tag{1}
\]
Absent sectors are omitted when \(d=2\).

All pair moments are one-dimensional radial integrals.
Let \(Q(z)=2I_1(z)/z\), the spherical angular integral.
With \(z=hr\) and radial weight \(e^{-\beta r^2/2}\,d\nu(r)\),
the unnormalized pieces are \(Q\) for the pair mass,
\(rQ'\) for \(a\),
\((4-r^2)(Q-Q'')/3\) and \((4-r^2)(2Q+Q'')/9\) for
the two variances of \(D\), and \(r^2(Q-Q'')/3\) for
\(\sigma_\perp\). Each is divided by the pair mass.
The reversible contractions in (1) are distinct from a
physical temporal transfer spectrum.

## Positivity and leading scales

The usual \(O(4)\) even sphere moments are positive sums
over pairings. Expand each graph weight in labeled strands
and integrate at the vertices to close the strands into
loops. Each loop contributes the trace of the ordered
orthogonal right-transport matrices. At identity the trace
is four. Under a small source its first derivative vanishes
and its second derivative is minus four times the squared
norm of the oriented sum of generator vectors. This follows
by differentiating the ordered product and using the trace
of each generator and of each product of two generators.
It also works for varying generator directions. Each term is
bounded above at flat connectors, since every orthogonal
trace has absolute value at most four. All differentiated
series converge absolutely on bounded compact source
intervals by the exponential expansion. Thus \(Z(g)\le Z(I)\)
and the Hessian of \(F\) is the mean squared loop circulation
in the positive identity ensemble.

For a prescribed unoriented simple cycle \(c\) of length \(\ell\),
insert an isolated marked loop by adding one labeled strand
on each of its edges. Its possible positions cancel the
factorial ratios of the edge expansions. At each visited
vertex the moment ratio is \(1/(4+n_v)\), where \(n_v\)
is the old number of incident strand ends. Deleting the
marked loop and relabeling the remaining strands reverses
the insertion. Therefore its mean multiplicity is
\[
      4\beta^\ell\,
      \mathbb E\prod_{v\in c}(4+n_v)^{-1}
      \ \ge\ 4\left(\frac{\beta}{4+2(d-1)\beta}\right)^\ell .
\]
Here each edge count has mean \(\beta\langle q_i\cdot q_j\rangle
\le\beta\). The product of inverse positive coordinates is
log-convex, so Jensen gives the lower bound. Triangles
span the cycle space for \(d\ge3\), as also follows from
the exact triangle-curl eigenvalues below. For \(d=2\)
there is one square. This establishes strict positivity
on the entire cycle space for every \(\beta>0\).

At small \(\beta\), the first terms with source-dependent
trace are degree-one strands on the shortest simple cycles.
Their factors are \(\beta^\ell/4^{\ell-1}\). For triangles the
squared circulation sum has eigenvalues \(2d,2(d-1),2(d-2)\)
in the \(A,B,C\) sectors in the edge norm. Sum over independent
signs on the three vertices. The three sign degrees separate.
The \(C\) pair occurs in \(d-2\) triangles. The \(B\) sum of
squared pairwise differences on a row uses its zero sum.
The \(A\) identity follows by summing triangle circulations
and using zero row sums for the complete axis graph. The
leading coefficients of (1) for \(d\ge3\) are therefore
\[
        \frac{\beta^3}{8}\bigl(d,d-1,d-2\bigr)+O_d(\beta^4),
\]
and \(\lambda_C=\beta^4/16+O(\beta^5)\) when \(d=2\).
For the unit-coefficient square circulation on one axis
pair, the central Hessian is \(4\lambda_C\). If each source
is placed on the first boundary edge of its two-edge
connector, the purely boundary faces add exactly
\(8(d-2)\beta\) to this curvature. Each such face contains
one selected boundary edge and the inward central
plaquettes have already been counted.

At large \(\beta\), anchor one spin at the identity.
The connected graph's energy deficit \(H_0\) is comparable
to the sum of squared distances to that anchor. Haar balls
and this coercivity give a shifted normalizer of order
\(\beta^{-3(2d-1)/2}\) and
\(\mathbb E H_0^2=O_d(\beta^{-2})\).
In a cycle source the constant and first-order variations
of the torque in the spin displacements from the anchor
cancel by skewness and zero divergence. The remaining torque
is bounded by \(C_d\|\alpha\| H_0\). Its variance and the
error in the mean quadratic term subtract at most
\(C_d\|\alpha\|^2\) from the flat \(\beta\|\alpha\|^2\)
response. Thus every cycle stiffness is \(\beta+O_d(1)\)
at fixed block size.

The spherical pairing expansion is the standard random-wire
representation of \(O(N)\) spins. See C. Benassi and D. Ueltschi,
*Loop Correlations in Random Wire Models*, Commun. Math. Phys.
374 (2020), 525–547, section 6, doi:10.1007/s00220-019-03474-9. The Hessian computation and simple-loop
insertion estimate above apply it to these Wilson connectors.
An independent Codex derivation checked the calculations and
supplied the insertion and Ward refinements. This is a fixed
one-center block calculation, with no cutoff-uniform claim.

## R479a certified finite responses

The directed positive-series computation enclosed all 32 channel
values. The maximum interval width was below
\(4.74\times10^{-34}\). Both RTX devices produced identical
64 angular rows. The Mac Bessel-based reader's 64 rows and eight
independent d=2 character values agreed with the bounds within
the registered allowance. The largest actual distance from
a bound was \(7.38\times10^{-15}\). The small-coupling
coefficient and high-coupling positivity gates passed.

For example, at \(\beta=8\) in four dimensions, the central
stiffnesses in A, B, C order are approximately
(7.5283787888291,7.5178955588356,7.5039790874115).
The two-dimensional square-channel value there is
(6.3708875114791). The full directed intervals and
independent summary are in the R479a evidence directory.
Only these fixed-block numbers were contracted in this test.
