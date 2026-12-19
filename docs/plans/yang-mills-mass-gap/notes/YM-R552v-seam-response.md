# YM-R552v. A two-crossing prediction test for the thermal ratios

## Result

The signed two-seam response of R552u (8) has the stated normalization.
Its sum is exactly a **finite** integral of one-link squared prediction
differences in three ordinary Wilson rings. No derivative on a graph
with extra detours is needed in this second formula. The middle ring
has unequal arcs. Conditioning in a common collar gives a sufficient
local estimate and a strong-coupling check. Even the full observations
of either crossing alone can miss a divergent cost in a positive transfer
control. A bounded cost does not supply the infrared sign.

## Labels

**Conjectured** for the paper deductions and controls, pending independent
review. **Source-claims** for the stated Wilson convention, the sharp
quarter estimate when invoked, and the conditional application of R552u.
No measurements or formal verification.

## Evidence

### 1. Signed derivative and geometry

Use the ordinary all-sector fundamental \(SU(2)\) Wilson law. Let \(P\)
be the spatial side and issued time period, \(a\) the mesh, \(V=(P/a)^3\)
and \(t>0\) a fixed physical step rounded to a common even number
\(h=t/a\) of mesh intervals. Use the issued coupling \(\beta\) and
the **same** spatial section and one-step transfer \(T\) throughout.
Write \(Z_j=\operatorname{Tr}T^j\), with the index in **steps** in
this note. No Perron normalization is required. Use both base lengths
\(n=(P-t)/a\) and \(P/a\), even on the schedule in Section 8. Set
\[
 B(n,h)=\log\frac{Z_n Z_{n+2h}}{Z_{n+h}^2}
       =\sum_{i,j=0}^{h-1} B(n+i+j,1).                           \tag{1}
\]
These are respectively \(\log M_-\) and \(\log M_+\) of R552u (3).
The sum is the double telescope of the two forward differences of
\(\log Z\). It includes odd intermediate periods.

For \(b=n+i+j\) pick two well separated crossings in the \(b\)-ring.
At each, keep the original time links and add two independent Haar
time layers and a spatial layer. Denote by \(D_k\) the sum of new
plaquette prices (both new crossings and all new spatial faces)
minus the original crossing prices at seam \(k\). Use the original
action exponent plus \(-\beta(uD_1+vD_2)\). Then
\[
 B(b,1)=\int_0^1\!\!\int_0^1
          \beta^2\operatorname{Cov}_{u,v}(D_1,D_2)\,du\,dv .       \tag{2}
\]
Indeed the partition functions at \(00,10,01,11\) are respectively
\(Z_b,Z_{b+1},Z_{b+1},Z_{b+2}\), since every unused link has probability
Haar measure. Each original spatial price is unchanged and each
inserted one occurs once when activated. Differentiating log partition
first in \(u\) gives \(-\beta\mathbb E D_1\). There is no mixed
contact term because \(D_1\) is fixed. The second derivative is the
displayed covariance. No symmetry of the two gaps is needed, including
at odd \(b\). The count is \(3+6+3=12\) affected prices per spatial
site per seam. In particular the per-face bound in R552u (9) gives
\(144 C t^2\) after summation. It can lose all cancellation.

For a sign check at equal parameters let \(L_u\) be the real symmetric
kernel at one detour with the original outer spatial half weights.
Time reversal interchanges the two new crossings. If the two gaps
contain \(j,k\) unchanged steps, \(j+k=b-2\), the partition function
is the Hilbert–Schmidt Gram of \(T^{j/2}L_uT^{k/2}\) and its \(v\)
counterpart, by cyclicity and symmetry. Fractional powers here are
spectral, with no probabilistic interpretation required. The mixed
log derivative on the diagonal is the squared speed of the normalized
vector, by the quotient rule. Away from the diagonal the sign is not
implied. Compare R263 Sections 1–3 and R290 (11) for earlier affinity
and normalized-vector arguments on different paths. The point of
the next calculation is to recover the **entire** sum (1) in ordinary
laws, retaining its sign without an arc length bound.

### 2. A positive Gaussian factor of the projected transfer

Identify each link with a unit quaternion, use \(d=3V\) spatial links,
and let \(A(X)\) be the exponential of minus half the spatial action
on slice \(X\), including \(\beta\). A site rotation acts by the usual
orthogonal left and right multiplications on each spatial link.
For product probability Haar \(dg\) on site rotations,
\[
 T(X,Y)= A(X)A(Y)\int\exp\{\beta(X\cdot(gY)-d)\}\,dg .
\]
Here \(X\cdot Y\) sums the real Euclidean inner products in the \(d\)
quaternion blocks. Write \(\gamma\) for standard Gaussian measure on
\(\mathbb R^{4d}\). Use
\[
 F(z,X)=A(X)\int \exp\{\sqrt\beta\,z\cdot(gX)-\beta d\}\,dg,
 \qquad T=F^*F,\qquad S=FF^* .                                   \tag{3}
\]
The product integral over \(z\) gives
\(\exp\{\beta((gX)\cdot(g'Y)-d)\}\) since
\(\|gX+g'Y\|^2=2d+2(gX)\cdot(g'Y)\).
Only \(g^{-1}g'\) remains in the action. This proves (3), including
the gauge projection. The kernels are positive pointwise and \(F\)
is Hilbert–Schmidt by the same integral on the diagonal. Consequently
\(S\) has the same nonzero eigenvalues with multiplicities as \(T\).

An ordinary sample with temporal transport \(U\) at a crossing can
supply \(g,g'\) by drawing fresh Haar \(g\) and setting \(g'=gU\).
For that crossing put
\[
                         J=gX+g'Y .
\]
In the split law the Gaussian coordinate given the field and frames
is \(Z=\sqrt\beta\,J+G\) with \(G\) standard normal, by completing
the square. Use fresh independent frames and noise at the two selected
crossings. At all other crossings the Gaussian can be integrated out.
This is the projected version of the Gaussian crossing of R193 and
the midpoint factorization of R338. It leaves the ordinary Wilson
law of the field unchanged.

### 3. The middle ring and the exact finite integral

Put \(r=n/2\). Use these ordered **crossing-to-crossing** arc lengths,
counting steps between the corresponding midpoints,
\[
   -:\ (r,r),\qquad 0:\ (r,r+h),\qquad +:\ (r+h,r+h).
\]
For the signals \(J=(J^{(1)},J^{(2)})\) at both crossings, observe
\(Y_u=\sqrt u\,J+G\), \(0\le u\le\beta\). The noise has \(8d\)
independent real components. For law \(i\in\{-,0,+\}\), write
\(p_{i,u}\) for the output law and \(m_{i,u}(y)=\mathbb E_i[J\mid
Y_u=y]\). The three posterior means are evaluated at the **same**
argument, drawn under law 0.

At \(u=\beta\), with respect to \(\gamma\otimes\gamma\), the output
densities in order are
\[
 p_-=\frac{(S^r)^2}{Z_n},\qquad
 p_0=\frac{S^r S^{r+h}}{Z_{n+h}},\qquad
 p_+=\frac{(S^{r+h})^2}{Z_{n+2h}} .                               \tag{4}
\]
Powers inside parentheses are operator powers evaluated at the two
arguments. Products between arc kernels and the outer squares are
pointwise. To check the lengths, the arc across one common spatial
slice contracts to \(FF^*\). Each additional whole crossing gives
one more factor of \(S\). Gluing both arcs gives the traces in (4).
In particular \(p_0=e^{B(n,h)/2}\sqrt{p_-p_+}\). The mean here is
geometric and normalized. It is an ordinary unequal-arc experiment,
with no choice of a phase or a prior on endpoint rings. Hence
\[
 B(n,h)=D_{\rm KL}(p_0\Vert p_-)+D_{\rm KL}(p_0\Vert p_+)           \tag{5}
\]
by adding the two log likelihoods pointwise.

The Gaussian derivative in R215 Section 2 now gives the identity
\[
 \boxed{\quad B(n,h)=\frac12\int_0^\beta
    \mathbb E_{0,u}\sum_{i\in\{-,+\}}
            \|m_{0,u}(Y_u)-m_{i,u}(Y_u)\|^2\,du .\quad}            \tag{6}
\]
For clarity, with Lebesgue output densities at amplitude \(c=\sqrt u\),
\(\partial_c p=-\operatorname{div}(p m)\) and
\(\nabla\log p=c m-y\). In the derivative of relative entropy the
two transport terms give
\(\int p_0(m_0-m_i)\cdot\nabla\log(p_0/p_i)\) by parts. This is
\(c\mathbb E_0\|m_0-m_i\|^2\). All signals are bounded at fixed
volume so Gaussian tails justify the operations, and the divergence
at zero amplitude is zero. Integrate to \(\sqrt\beta\). In particular
there is **no** large precision tail. Unlike the endpoint identity
(4), a geometric mean identity at intermediate \(u\) is unnecessary.

By translations, spatial axis permutations and exchange of the two
crossings by reflection, any one common crossing-link block \(e\)
gives the same expected contribution. The posterior mean of the
sum is unchanged by reversing the crossing and exchanging its two
frames in law. Equivalently choose \(e\) uniformly among the \(6V\)
blocks. The exact condition for (3) of R552u is therefore
\[
 \int_0^\beta \mathbb E_{0,u,e}\!
        \sum_{i\in\{-,+\}} |m_{0,u,e}-m_{i,u,e}|^2\,du
                          =O(1/V)                               \tag{7}
\]
for **both** choices of \(n\). The conversion factor to \(B\)
is \(3V\). This involves one bounded quaternion signal at a time.
The conditioning still sees all the observations. It would be an
error to condition on that one link alone.

An exact variation is to reveal blocks in any fixed order, one
at a time from precision zero to \(\beta\), leaving earlier blocks
at \(\beta\) and later ones at zero. Apply the same Gaussian
derivative to one output block, conditionally on the earlier outputs,
then average under the middle law. The sum of the increments telescopes
by the entropy chain rule. This gives (6) with one integral per block
and posterior means under the indicated partial observations. It also
allows a random order independent of the field. No extra prior over
the three laws is used.

### 4. A Wilson-local sufficient estimate

Use the simultaneous observations in (6). Place the crossing of
interest at time \(0\to1\), the link base at spatial zero, and
choose \(R\ge2\) with \(2R+4<\min(P/a,r)\). In a time strip
containing this box, change spatial variables by site rotations
so the two spatial fields at the crossing are \(gX,g'Y\).
At fixed frames this preserves Haar. Since the original transport
is \(g^{-1}g'\), the crossing is now in temporal gauge. Extend the
rotations recursively up and down the strip using each intervening
temporal transport to set it to identity. Do not do this around
the whole torus. The unused temporal holonomy remains outside the
box. One can condition on all these frame and thread variables
before changing the spatial variables. In the interior the resulting
specification is independent of their values, with the dependence
on the rest entering through boundary data.

Use all spatial links based in \([-R,R]^3\) on layers
\(-R+1,\ldots,R\) as interior variables. Freeze their exterior
neighbors in the transformed coordinates. Only spatial plaquettes
and vertical dot products involving the interior enter its law.
Write \(X_j\) for the rotated spatial links at time \(j\).
The observation on a crossing link with both ends in time inside
this box has signal \(X_{0,e}+X_{1,e}\). At precision \(u\) its
Gaussian likelihood adds
\[
 \sqrt u\,y_e\cdot(X_{0,e}+X_{1,e})
           -\tfrac u2|X_{0,e}+X_{1,e}|^2
\]
to the log density up to a constant. Thus its vertical coefficient
is now \(\beta-u\), and each of the two links has the same linear
field \(\sqrt u\,y_e\). All other interior couplings are unchanged.
The observation of the other crossing, and the rest of this crossing,
involve only exterior links. This proves equality of the local
posterior specification for the three geometries at a common
interior observation \(y\), with potentially different mixtures
of boundary conditions. No independence of the two exterior laws
is required.

Let \(b_{R,u}(\eta,y)\) be the local posterior mean of the central
quaternion sum with frozen exterior \(\eta\). Define
\[
 \begin{split}
 \Delta_R(u,y)&=\sup_{\eta,\eta'}
          |b_{R,u}(\eta,y)-b_{R,u}(\eta',y)|,\\
 A_R(\beta)&=\int_0^\beta
       \sup_\zeta\mathbb E_{\zeta,u}[\Delta_R(u,Y)^2]\,du .
 \end{split}
\]
In the last expectation draw the **prior** in the finite box with
frozen \(\zeta\), then generate just the crossing observations in
the box. Boundary values comprise the spatial or vertical neighbors
needed by the specification. These are compact parameter spaces
and continuous integrals. Both posterior means in each difference
in (7) lie in the convex hull of the local means. The diameter
does not grow on taking the convex hull. For the outer expectation
under the middle law first condition on the exterior **before**
observing. This proves
\[
                    B(n,h)\le 6V A_R(\beta).                       \tag{8}
\]
At \(R=\lfloor P/(8a)\rfloor\) for eventually fitting boxes, it
suffices that \(A_R(\beta)=O(R^{-3})\) with the requisite ordered
constants. The estimate uses only a cut box with one observation
plane. This is a sufficient worst-boundary condition. The equivalent
condition (7) involves only the actual posterior mixtures. One
can use their mean difference directly instead of their diameter.

### 5. Strong-coupling check

In the above box each spatial link has four magnetic staples with
three partners each and at most two vertical neighbors. A one-link
conditional law is a unit three-sphere tilted by a vector field.
In chord metric a partner displacement changes that field by at most
\(\beta\) times the displacement per incidence. Observations add
fixed linear sources and can only decrease the vertical coefficient.
By R136 (2), the one-link Wasserstein coefficient is at most
\(\beta/4\) per incidence even for unbounded source strengths.

For clarity take two box posteriors at common \(y\) and different
boundaries. Minimize the expected sum of chord distances among
couplings. A conditional optimal recoupling of just one link
preserves both marginals. Optimality therefore bounds the expected
distance there by the sum of neighboring expected distances times
\(\beta/4\) with multiplicities. Equivalently one can use the
finite heat-bath comparison in R133. Starting from diameter 2, at
distance at least \(j\) from the exterior the result is at most
\(2\xi^j\), where \(\xi=14\beta/4\), by induction. Each partner
step changes a base coordinate by at most one. Both central links
are at distance at least \(R\). Hence
\[
 \Delta_R\le4\xi^R,\qquad B(n,h)\le96\beta V\,\xi^{2R}.             \tag{9}
\]
This verifies (8) with decay at couplings bounded strictly below
\(2/7\). R133 already gives a full trace and gap estimate there.
This calculation checks the conditioning and constants of the new
observable. It does not reach running weak coupling.

### 6. Analytic controls and losses of information

**Either crossing alone can miss divergent curvature.** Take even
integer physical \(P\), a fixed integer \(t>0\), and mesh \(a=1/N\)
with \(N\) even, cutoff first. Use \(k=P^3\) independent binary
spins with transfer
\(T_a(x,y)=(1+\rho xy)/2,\ \rho=e^{-a/P}\), \(x,y=\pm1\).
This is a strictly positive transfer with nonnegative spectrum.
It has the Gaussian factor (3) without gauge projection, up to a
common scalar, at \(\beta=\operatorname{arctanh}\rho\) by
\(T_a\propto e^{\beta xy}\). Here a crossing signal is \(x+y\).

The log trace at physical period \(l\) equals
\(k\log(1+e^{-l/P})\). Its second derivative is
\(k e^{l/P}/(P^2(1+e^{l/P})^2)\). Thus either log ratio in (1)
is asymptotic to \(t^2 P e/(1+e)^2\) in the outer limit. Yet for
each fixed \(P\) the two-spin law of one crossing has a uniform
initial sign and flip probability
\[
        \frac{(1-\rho)(1-\rho^{l/a-1})}{2(1+\rho^{l/a})}.
\]
This follows by multiplying the step and the complementary
transition. It is a positive constant depending on \(P,l\) times
\(a\), to leading order. Between the middle and either endpoint
the single-crossing relative entropy is \(O_P(a)\) per spin, by
the Bernoulli formula. Summing over all \(k\) and then processing
by the one-crossing noise cannot increase it. Even at the terminal
precision this tends to zero in the cutoff limit. The middle
experiment in (6) really needs both crossings. Looking only at
the local output without conditioning on the other crossing
loses the comparison.

**The integrated requirement need not follow from the endpoint
prediction.** For the same control, round the sign at either cut
from its terminal noisy signal. Outside flips the signal is exactly
twice that sign. At fixed \(P\) the error probability tends to zero
under each of the three laws by the flip formula and \(\beta\to\infty\).
Under the middle observation law each of the three terminal
posterior means tends in mean square to twice the observed sign.
Here is the check for a mismatched posterior. For fixed \(P\) each
of the four no-flip sign pairs has probability bounded below under
every law, by the positive limiting transition probabilities on
both arcs. Conditional on such a pair the Gaussian density is
identical in all three experiments. The middle probability of
at least one flip tends to zero, and the predictions are bounded.
Thus the vanishing matched errors under the endpoint laws transfer
to the middle law on the no-flip components. Independence across
spin labels leaves only the two corresponding observations for
each prediction. Consequently even the sum of the terminal squared
differences tends to zero at fixed \(P\). Replacing the integral
by a test of the endpoint integrand is invalid.

**Bounded curvature alone is insufficient.** Taking \(k=P^2\)
instead gives a bounded, generally nonvanishing log ratio with no
uniform positive lower bound on the finite excitation energies.
For a gapless **returned** word, tensor these spectators with the
slow chain of R552u Section 5 and let the marks ignore the spectators.
The chain adds a vanishing term to the log ratios since its thermal
trace tends to one at all three periods. Its filtered boundary word
has spectral support down to zero in the ordered limit, by the
half-line calculation there. This tests the distinction between
the thermal input and the sign, without identifying the abstract
model with Wilson theory.

### 7. Relation to the actual infrared question

If (7) holds for both geometries then R552u (3) holds. Its Hölder
comparison transports the presence of energy bands. It does not
exclude any particular band. Under the other hypotheses of R552u,
one still needs its normalized signed comparison (2) on all fixed
translates with a common \(q<1\) on a filtered determining list.
Use \(N\to\infty\) at fixed issued period, then the same selected
outer indices for all entries, then any filter approximation with
the fixed base estimates of R552u Section 3, then late depth. No
auxiliary rectangle is assigned a native limit. No estimate on
the full commutant has been used.

### 8. Evidence trail

The source readings included the following, with `N` denoting
`docs/plans/yang-mills-mass-gap/notes`. The R552u parent is
`66c232cfc`. The indicated R133, R193, R202, R215, R263, R290 and
R338 files read on master were unchanged against `8b263c21` in
the ancestry of this packet.

```sh
git show 66c232cfc:$N/YM-R552u-weighted-return.md | sed -n '226,316p'
git show master:$N/YM-R263-insertion.md | head -116
git show 8b263c21:$N/YM-R263-insertion.md | sed -n '117,135p'
git show master:$N/YM-R290-paired-response.md | sed -n '122,168p'
git show master:$N/YM-R193-transfer-decay.md | sed -n '107,142p'
git show master:$N/YM-R338-midpoint-shift.md | sed -n '40,78p'
git show master:$N/YM-R202-soft-observations.md | head -44
git show master:$N/YM-R215-entropy-trace.md | sed -n '57,88p'
git show 8b263c21:$N/YM-R133-periodic-transport.md | sed -n '40,76p'
git show 8b263c21:$N/YM-R136-ball-transport.md | head -30
git -C "$S" show "$V:lean/YM/Slice/Hamilton.lean" | cat -n | sed -n '14,38p;90,137p'
git -C "$S" show "$V:lean/YM/Lattice/Scale.lean" | cat -n | sed -n '20,36p;57,72p'
```

Here `S` denotes `OpenAI-YM-20261104` and
`V=c1bb5a5566b2bad9d593980d470439f815895317`. The slice source at
lines 23–25, 97–110 and 126–130 gives the crossing convention, spatial
half weights and reflection. The scale source at lines 26 and 69
gives the factor of four. For the quarter estimate see also the
local Hexagon v7 source, `main.tex:50473–50493`, Theorem 682.
All controls above are hand derivations.

## Not done / not checked

**GAP:** Neither the actual average in (7) nor the sufficient box
estimate (8) has been bounded along the physical running. The
infrared sign remains separate. No device runs, kernel checks,
independent proof audit or continuum conclusion.

## Resume here

Check the factors of two in (3)–(7) and the conditioning after
the change of frames in Section 4. The next local target is a
transport estimate for the observed box retaining the dependence
of the chordal comparison on the actual staple field. Compare
any improvement against R133 at fixed coupling and against
\(O(R^{-3})\) along the running sequence separately.
