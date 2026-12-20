# YM-R552w. Magnetic squares in a temporal-gauge strip with a noisy crossing

## Result

For isotropic four-dimensional Wilson \(SU(2)\) at \(0<\beta\le8/25\),
a four-link spatial update gives the R133 end ratio with
\(\theta=11/10\). This extends its \(2/7\) single-link window on the
same strip. It bounds the full periodic trace and the fixed-mesh gap.
Two unobserved strips also bound the actual conditional differences
of R552v (7), uniformly in the Gaussian observations on the crossings.
The proof uses a spatial torus. It leaves the cube test R552v (8) open
in the extra range and gives no running-coupling conclusion.

## Labels

**Conjectured** for these paper deductions pending independent review.
**Source-claims** for R136 (2), the R133 transfer dictionary and the
R552v Gaussian identity used below. No numerical run or formal check.

## Evidence

### 1. The block and the single-link input

Follow R133 on a spatial torus of side \(L\ge4\), \(V=L^3\),
\(E=3V\) links. Use probability Haar, \(\tau=\operatorname{ReTr}/2\)
and the Euclidean chord on unit quaternions. Put
\[
 H(X)=\exp\left(\tfrac\beta2\sum_{p\ {\rm spatial}}\tau(X_p)\right),
 \qquad A(X,Y)=H(X)H(Y)\exp(\beta\sum_e X_e\cdot Y_e).
\]
Here \(A\) denotes the auxiliary transfer, unlike the half weight in
R552v. An overall constant per layer cancels. Fix both ends of the
strip of length \(m\). Allow the common final field at each link to
lie anywhere in the unit ball, omitting the final half weight.

Resample all four links on a single spatial square at an interior
time. Use the orientation of the square, inverting links as needed.
The block conditional has density proportional to
\[
 \exp\{\sum_{i=1}^k b_i\cdot x_i+\beta\operatorname{Re}(x_1\cdots x_k)\},
 \qquad |b_i|\le5\beta,\qquad k=4.                              \tag{1}
\]
Distinct spatial squares share at most one link. Each field comes
from three other squares and two time neighbors. Its change divided
by \(\beta\) is at most the sum of nine exterior spatial distances
and two time distances, counting occurrences. Multiplication by unit
quaternions and inversion are isometries. The form (1) at smaller
\(k\) arises by conditioning, with intervening constants absorbed
by isometries of free variables. There is **no** observation field
in (1). Compare the conditional law and elimination in DS2 Sections
1–3. We use a recursion on marginal distances in place of estimates
on the derivatives of a log integral.

Write \(\nu_b\) for the spherical tilt by \(\exp(b\cdot x)\) and
\(a_d(s)=|\mathbb E_{\nu_b}x|/s\) for \(|b|=s\) in dimension \(d\),
continuously extended at zero. By R136 (2),
\[
 W_1(\nu_b,\nu_{b'})\le |b-b'|\int_0^1 a_4(|(1-v)b+vb'|)\,dv,
 \qquad a_d(s)\le 1/d.                                         \tag{2}
\]
We need a small saving over the uniform quarter. The normalized
spherical integral \(Z_d(s)\) has series
\(\sum_{j\ge0}(s^2/4)^j/[j!(d/2)_j]\) with rising factorials, by
integrating the even powers against \((1-t^2)^{(d-3)/2}\) on
\([-1,1]\) and normalizing. Differentiating and subtracting series
gives \(Z'_d=s Z_{d+2}/d\) and
\(Z_d-Z_{d+2}=s^2 Z_{d+4}/[d(d+2)]\). Thus
\(a_d=1/(d+s^2 a_{d+2})\), and using \(a_8\le1/8\) gives
\[
                 1-4a_4(s)\ge\frac{s^2}{24+3s^2/2}.             \tag{3}
\]

### 2. Marginal recursion and a joint coupling

Change only \(b_i\), by distance \(\beta d\). Let \(w_j\) be the
chordal \(W_1\) distance between the two **one-coordinate** marginals
at \(j\). Seek bounds \(w_i\le A_k d,\ w_j\le B_k d\) for \(j\ne i\).
Set \(c=\beta/4\). At \(k=2\) use inversion to write the interaction
as \(\beta x\cdot y\), with the changed field at \(x\).
Conditioning on \(x\) and coupling the conditional laws of \(y\)
gives \(w_y\le c w_x\), since the changed field drops out.
Conversely couple the two \(y\) marginals optimally. Compare the
conditional laws of \(x\) first at the old \(y\), changing its
external field, then at the new field, changing \(y\). This gives
\[
 w_x\le c(1-\delta)d+c w_y,\qquad
 \delta=\frac{\beta^2(1-36c^2)}{24+27\beta^2/2}.                  \tag{4}
\]
Indeed, at every deterministic field \(b\) on the first segment put
\(s=|b+\beta y|\). Under the old marginal,
\(|\mathbb E y|\le6c\) by conditioning on \(x\) and applying (2)
to the conditional mean with field of norm at most \(6\beta\).
For \(|b|\le2\beta\) one has \(s\le3\beta\) and
\(\mathbb E s^2=|b+\beta\mathbb E y|^2+
\beta^2(1-|\mathbb E y|^2)\). For \(|b|>2\beta\), \(s\ge\beta\)
pointwise. In both cases (3) gives
\(\mathbb E(1-4a_4(s))\ge\delta\). This proves (4) by (2).
Take
\[
            A_2=\frac{c(1-\delta)}{1-c^2},\qquad B_2=c A_2 .
\]

For \(k=3,4\) condition on a link \(u\). Changing its value to
\(u'\) changes the marginal law of any remaining target by at most
\(D_{k-1}|u-u'|\), where \(D_l=5B_l\). Indeed rotate a neighbor
of \(u\) in cyclic order **different** from the target. One exists
since \(k\ge3\). For a following neighbor \(z\), replace \(z\)
by \((u')^{-1}u z\) in the new integral, or for a preceding
neighbor use \(z u(u')^{-1}\). Cyclic permutation preserves the
real part. After this substitution the interactions agree and
only the field at \(z\) changes, by at most \(5\beta |u-u'|\).
Both fields have the same norm. Absorb the common fixed quaternion
into that neighbor in both integrals and invoke the off-diagonal
bound at size \(k-1\).

Disintegrating the marginal of \(i\) over that of \(j\ne i\),
change \(b_i\) at fixed \(j\), then change the conditioning value
by the preceding argument. In reverse order of disintegration,
\(b_i\) disappears on conditioning. Consequently
\[
 w_i\le A_{k-1}d+D_{k-1} w_j,\qquad w_j\le D_{k-1} w_i,\qquad
 A_k=\frac{A_{k-1}}{1-D_{k-1}^2},\qquad B_k=D_{k-1}A_k.          \tag{5}
\]
These two comparisons may use different couplings. Positivity of
the denominators is checked below.

For the joint distance with sum cost start by coupling the changed
link optimally. Expose the other links in cyclic order by optimal
couplings of their successive conditional marginals. The product
of exposed links moves by at most the sum of their distances.
At the second and third draws absorb this product into the **last**
link by the rotation above. The new expected distance is bounded
by the previous accumulated cost times \(D_3,D_2\), respectively.
At the last draw use (2) directly, costing at most \(c\) times
the accumulated cost. Optimal conditional couplings can equivalently
be approximated by measurable ones using finite partitions of the
compact sphere of vanishing mesh, solving finite transport with
a fixed tie break and lifting within cells by the conditional laws.
The cost error vanishes by the triangle inequality. Telescoping
multiple field changes one at a time now proves the joint bound
\[
 W_{1,\mathrm{sum}}\le K\sum_i |b_i-b_i'|/\beta,\qquad
 K=A_4(1+D_3)(1+D_2)(1+c).                                    \tag{6}
\]

All upper bounds here are rational. Up to \(\beta=31/100\),
\(A_2\le .0775/(1-.0775^2)<.078\). From there to \(8/25\),
\(\delta\ge .31^2\cdot .76/26>.0028\), so
\(A_2\le .08\cdot .9972/.9936<.08030\).
Substitution by positive cross multiplication gives
\[
 D_2\le .03212,\quad A_3<.08039,\quad
 D_3\le5\cdot .03212\cdot .08039<.01292,\quad A_4<.08041.
\]
Thus \(K<.08041\cdot1.01292\cdot1.03212\cdot1.08<.09081\) and
\(K(9+11/10+10/11)<1\). The quarter alone with no saving in
(4) need not certify this endpoint.

### 3. From interior recoupling to an end ratio

For \(m\ge2\), compare two initial slices with a common terminal
field. Minimize the expected sum of chord distances on all interior
links among couplings of the two strip laws. Compactness gives a
minimizer. Write \(S_j\) for its expected total on layer \(j\).
Set \(S_0\le2E\) to the initial distance and \(S_m=0\).
Condition on both exteriors of one square and redraw that square
using a coupling of the respective Gibbs conditionals given their
own exteriors. This preserves both strip marginals. Hence the old
cost on the square is at most the expected right side of (6).
Sum over every square of layer \(j\). Each link is counted four
times on the left. For each of its twelve ordered spatial partners
the shared square is excluded once, leaving three occurrences.
Both time neighbors occur four times. The incidence counts also
hold on summing by the perturbed link instead of the resampled one.
Division by four gives
\[
 S_j\le K(9S_j+S_{j-1}+S_{j+1}),\qquad
 S_j\le2E\theta^{-j},\quad\theta=11/10.                          \tag{7}
\]
Indeed the last expression is a supersolution and a positive maximum
of the difference would contradict \(11K<1\).

Write \(K_m\) for the kernel of \(A^m\). Drop the endpoint factors,
vary the common terminal field from \(Y\) to \(Y'\) along a chord
and subtract logarithmic derivatives for the two starts. The result
pairs the displacement with the difference of penultimate means,
times \(\beta\). Boundedness allows differentiation. The sum of
mean distances is at most \(S_{m-1}\) and each displacement is at
most two. Restoring the canceled factors gives
\[
 \left|\log\frac{K_m(X,Y)K_m(X',Y')}{K_m(X,Y')K_m(X',Y)}\right|
 \le \Delta_m=4\beta E\theta^{1-m}.                              \tag{8}
\]
At \(m=1\) use the electric scalar products directly.

For clarity, R133 identifies the physical transfer with \(A\)
times commuting site gauge averaging. The Gram expansion of the
electric exponential gives positive spectrum in the nonnegative
sense and the diagonal trace formula. The strictly positive simple
Perron state \(\phi\) is gauge invariant by uniqueness, so the
leading value \(\lambda_0\) agrees. Normalize \(\|\phi\|_2=1\).
The kernel \(K_m(X,Y)/(\lambda_0^m\phi(X)\phi(Y))\) has unit row
and column integrals against \(\phi^2 d\mu\). Integrating its
cross inequality (8) over independent primed arguments bounds it
pointwise by \(e^{\Delta_m}\). Thus
\[
 1\le Z_m/\lambda_0^m\le\operatorname{Tr}A^m/\lambda_0^m
       \le e^{\Delta_m},\qquad \lambda_1/\lambda_0\le10/11.     \tag{9}
\]
For the last assertion take \(m\)-th roots of \(e^{\Delta_m}-1\)
at fixed \(L\) and send \(m\) to infinity. This concerns the full
physical spectrum at these bare couplings. The update is on four
spatial links at one time. The R98b obstruction for a single
entire time column and coordinatewise influences does not apply.

### 4. Application with sources on both observed crossings

Use exactly R552v Sections 2–4. On the same spatial torus take
\(n=2r\), \(r\ge2\), \(h\ge0\) integral. The crossing midpoint
separations in order are \((r,r),(r,r+h),(r+h,r+h)\). For either
crossing relabel it \(0\to1\). Keep the full spatial layers from
\(-s\) to \(1+s\), with \(s=r-1\). In the shortest ring these
are distinct and the other crossing joins the two **end** slices
outside the strip. In the longer rings no observation of that
other crossing touches an interior variable.

Condition on the frame and time-link variables as in R552v. Starting
at the chosen crossing use its frames to rotate the fields and
continue recursively along this open strip, leaving any holonomy
outside. Spatial Haar and the spatial action are preserved. Given
the two rotated end slices \(U,W\), the two middle slices \(X,Y\)
therefore have law proportional to
\[
 K_s(U,X) \,A(X,Y)\,
 \exp\!\left[\sum_e\{\sqrt u\,y_e\cdot(X_e+Y_e)
             -\tfrac u2|X_e+Y_e|^2\}\right] K_s(Y,W)\,d\mu(X)d\mu(Y).
                                                                    \tag{10}
\]
Here \(0\le u\le\beta\), \(y\) is the observation at this crossing
and the other observation enters the law of the exterior. The
central electric coefficient is \(\beta-u\) with the same linear
source on the two links. It may vanish. No norm restriction on
\(y\) was used. In particular one cannot apply (1) on those layers
with the old field bound.

Vary the ends in (10) at fixed \(y\). The central factor cancels
from the ratio. The oscillation of its log density ratio is at
most \(2\Delta_s\) by (8), once per unobserved strip. Thus total
variation in the supremum-over-events convention is at most
\(d_s=\min(1,e^{2\Delta_s}-1)\), since the normalized density ratio
has mean one. The mean of any signal \(X_e+Y_e\) varies by at most
\(4d_s\), using diameter four. Mixtures over the ends, even with
different posterior weights, satisfy the same bound by averaging
over independent ends from the two mixtures. This gives, at every
common observation under the three geometries,
\[
 |m_{0,u,e}-m_{i,u,e}|\le4d_s,\qquad
 0\le B(n,h)=\log\frac{Z_nZ_{n+2h}}{Z_{n+h}^2}
         \le 96\beta V d_s^2 .                                   \tag{11}
\]
Indeed R552v (6) has \(6V\) quaternion blocks, two competitors,
and a factor \(1/2\). The same diameter argument works with any
subset observed at individual precisions. An independent scalar
bound \(B(n,h)\le\Delta_n+\Delta_{n+2h}\) follows directly from
(9). It bypasses the pointwise posterior comparison.

Take \(L=P/a\), both \(n=(P-t)/a,P/a\) and \(h=t/a\) with the
common rounding and parity of R552v. At fixed \(P>t\) the power
of \(L\) in \(\Delta_s\) loses to exponential decay in \(s\).
Thus the left side of R552v (7) is even \(o(1/V)\) as the cutoff is
removed along any such sequence with \(0<\beta\le8/25\). The outer
return in \(P\) comes second. This checks the thermal input alone
on that restricted sequence. Equation (10) uses the entire spatial
section. It gives no uniform comparison with arbitrary lateral
pins on a subcube.

### Source record

Read from the repository root with \(N\) set as below. The relevant
statements are R133 (3)–(4), R136 (2), the R98b result and R552v
(3)–(9). The source text is the output of these commands.

```sh
N=docs/plans/yang-mills-mass-gap/notes
git show 8b263c21:$N/YM-R133-periodic-transport.md | head -78
git show 8b263c21:$N/YM-R136-ball-transport.md | head -35
git show 8b263c21:$N/YM-R98b-necessary-column-response.md | head -17
git show c70543129:$N/YM-R552v-seam-response.md | head -136
git show c70543129:$N/YM-R552v-seam-response.md | sed -n '135,304p'
```

Compared the separate DS2 conditional law and its DS2b/c applications
at the review pins on local item 13. No numerical coefficient or
hereditary conclusion from them is used.

## Not done / not checked

**GAP:** No estimate at running weak coupling, no uniform infrared
sign for the native three-delay test, and no determining-family
conclusion. The fixed-mesh rate in (9) has a restricted coupling
hypothesis. No claim for ordinary four-dimensional hereditary
updates, W4F, G116 or their thresholds. No independent audit yet.

## Resume here

Review the two different uses of marginal and joint couplings in
Section 2, the incidence count in (7), and the shortest ring in
(10). A separate test for R552v (8) would have to pay for lateral
pins and unbounded fields on the marked layers. One possible route
is to use (2) with its field decay on strongly tilted links and
choose the last exposed link to absorb the conditioning rotation.
