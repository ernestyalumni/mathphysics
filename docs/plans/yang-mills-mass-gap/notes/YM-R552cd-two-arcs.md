# YM-R552cd. Two Wilson arcs and a signed six-step test

## Result

One ordinary six-leg trace with separate pin indicators
can test the short conditional angle without any conditional
reciprocals. Under a short thermal bound the resulting
supremum vanishes exactly when the original mean angle
defect vanishes. A sixth-trace error pays finite positive
compression. Without the indicators there is a universal
one-half bound and even a strictly better bound can miss
a bad bridge. The running Wilson sign is open.

## Labels

**Conjectured** for the reductions and controls pending review.
**Source-claims** for the original transfer, the R552bs
native implication and R552bx persistence. Use the integrated
notes at `087cfdb1a`, especially R552by (BY), R552bz (BZ)
and R552bt (BT). This concerns full ordinary Wilson slices,
separate from the native block variance and fixed-corner
calculations.

## Evidence

### 1. A trace involving only separated single-slice readings

Fix the issued period \(P\) and spatial geometry, a cutoff
and three consecutive aligned sample spacings \(a,b,c\)
of R552bs Section 1. Let
\[
       t=a+b+c,\qquad d=P-t,\qquad h_0=h_P .
\]
Assume at least eight sample spacings. Use the actual
ground-normalized positive Wilson powers \(K_l\), including
both spatial half weights, and \(S(l)={\rm Tr}\,K_l\).
The six-step trace below uses the **same** spatial torus,
coupling and powers. Its duration \(2t\) is an algebraic
comparison at this regulator. We take no new continuum
family at period \(2t\).

In order around the trace use the six slice variables
and durations
\[
             x\xrightarrow{a}u\xrightarrow{b}v
             \xrightarrow{c}y\xrightarrow{c}v'
             \xrightarrow{b}u'\xrightarrow{a}x .
\]
For \(|f|,|g|\le1\) real single-slice functions define
\[
 D_f=f(u)-f(u'),\quad D_g=g(v)-g(v'),\qquad
 W_\rho=D_fD_g-\tfrac{\rho}{2}(D_f^2+D_g^2).
\]
For a common \(0<\rho<1/2\), put
\[
 \Delta=\sup_{E,F,f,g}
   {\mathbb E}_{2t}\big[1_E(x)1_F(y) W_\rho\big].                \tag{1}
\]
Here \(E,F\) are measurable single-slice sets. The
expectation integrates the six kernel factors against
product Haar and divides by \(S(2t)\). The four choices
may change with cutoff but each depends only on its
indicated variable. In particular \(f,g\) see neither pin.
The supremum is nonnegative since zero tests are allowed.
Using separate weights in \([0,1]\) in place of the
indicators gives the same supremum by integrating over
their level sets. Gauge-invariant choices suffice. Indeed
each vertex can be gauge averaged independently, including
the two occurrences of a test. Mixed products use the
separate averages, while the negative square penalties
can only improve upon replacing a squared reading by
the square of its gauge average. Apply the level-set
argument to the resulting pin weights.

**Claim.** Suppose \(a,b,c\to h_0\) through cutoff and
\(s=S(\tau_N)\) is eventually bounded with aligned
\(\tau_N\to\tau_*\in(0,3h_0)\). Alternatively allow
\(\tau_*<4h_0\), still positive, with the additional
clipped overlap condition of BZ Section 2. For each such
position on the fixed issued ring,
\[
           \Delta\longrightarrow0\quad\Longleftrightarrow\quad
           \bar e\longrightarrow0 ,                            \tag{2}
\]
where \(\bar e\) is the R552bs (2) bounded conditional
defect averaged at the true pins of the original ring.
Sections 2–4 below prove the claim. Section 5 gives a
finite bound on (1) without any thermal cap.

### 2. Changing the pin weight

Use the BY Section 1 diagonal probability reference
\(\xi\) at \(\tau_N\). Thus \(d\xi=D\,dx\) with
\(D(x)=K_{\tau_N}(x,x)/s\) and
\(k_l(x,y)=K_l(x,y)/\sqrt{D(x)D(y)}\).
In this section integrals over \(x,y\) use
\(\xi^{\otimes2}\). Put
\[
 A=k_a,\quad B=k_b,\quad C=k_c,\quad Z=k_t,\quad H=k_d,
\quad
 J_{xy}=A(x,u)B(u,v)C(v,y)\,d\xi(u)d\xi(v).
\]
The mass of \(J=J_{xy}\) is \(Z(x,y)\).
Write \(q_J(f,g)\) for its mass times
\(2{\rm Cov}(f,g)-\rho({\rm Var}(f)+{\rm Var}(g))\)
under the normalized law, and \(L(J)=\sup_{f,g} q_J(f,g)\).
These expressions are zero at zero mass.

The six-step integral at fixed pins uses \(J\otimes J\).
Expanding the two differences gives exactly
\[
 \Delta S(2t)=
   \sup_{E,F,f,g}\int_{E\times F} Z q_J(f,g) .                   \tag{3}
\]
In particular the pin density in this trace is
\(Z^2/S(2t)\), while the physical pin density in
R552bs is \(ZH/S(P)\). All reference factors cancel
once around either cycle. Put \(I=\int Z L(J)\).
Then
\[
 0\le S(2t)\Delta\le I,\qquad
 \bar e^4\le \frac{S(2d)}{2S(P)^2} I .                           \tag{4}
\]
Indeed BY (2) gives \(2\bar e^2\le\int H L(J)/S(P)\).
Apply Cauchy–Schwarz using
\(0\le L(J)\le 2 Z\) and \(\int H^2=S(2d)\).
Thus the forward estimate retains the complementary
thermal arc and requires no pointwise lower bound on
either pin density.

Conversely \(\bar e\to0\) implies \(I\to0\) under
either thermal hypothesis of (2), even without the
extra BZ overlap. Here use BY (2) in the other direction,
\(\int H L(J)\le2S(P)\bar e\), with \(S(P)\le s\)
eventually. From every subsequence extract the common
reference coupling of BT Sections 1–2. Since both
\(2t,2d\) have limits strictly above \(\tau_*\),
\(Z,H\) converge strongly in \(L^2\) there to kernels
with identical positive sets up to null sets. Thus
\(Z^2,ZH\) converge in \(L^1\) to nonnegative densities
\(p,q\) with \(p\,d\xi^{\otimes2}\ll q\,d\xi^{\otimes2}\),
where the measures here mean the coupled product reference.
For the moving bounded functions \(l=L(J)/Z\in[0,2]\)
we have \(\int q l\to0\), hence \(\int p l\to0\)
by truncating the fixed limiting density ratio \(p/q\).
It follows that \(I=\int Z^2 l\to0\) on the extraction.
This proves necessity along the original sequence.
A sign violation in the comparison ring alone at one
finite regulator does not quantify a returned violation.

### 3. Paying for choice of the tests after seeing both pins

The nontrivial direction is to bound \(I\) by (1).
Under the thermal and overlap hypotheses stated before
(2), for each \(\epsilon>0\) there exist inner
and pin partitions with numbers of cells bounded
through cutoff, depending on \(P,\epsilon\). If the pin
count is at most \(m_W\), then for any \(M>0\),
\[
 I\le m_W^2 S(2t)\Delta +32M\epsilon
                        +5\int_{Z>M} Z^2 .                      \tag{5}
\]
In the shorter window \(Z\le s\) eventually so take
\(M=s\). In the larger window the last term tends to
zero uniformly for late cutoffs as \(M\to\infty\).
For example BY (6) applied to \(t\) gives a uniform
\(L^3\) bound on \(Z\), since \(3h_0>2\tau_*/3\).

Here are details of the partition estimate. For a signed
measure \(M'\) write \(b(M')=\sup|\int f(u)g(v)dM'|\)
over the bounded tests. Take the inner and pin conditional
expectation projections \(Q,W\) of BY. First replace
\(B\) by \(QBQ\), writing \(J'\) for the result with
the original wings \(A,C\). Next use \(WAQ,QCW\)
as wings and let \(J''\) be the resulting **cell array**
on the \(Q\) labels. Denote the array of \(J'\) masses
on those labels by \(J'_{\rm cell}\). One can achieve
\[
 \int \eta(x,y)\le\epsilon,\qquad
 \eta=b(J-J')+\|J'_{\rm cell}-J''\|_{\ell^1}.                    \tag{6}
\]
Indeed BY (4) and the proof of (5) there bound the
integral by
\[
         S(4a)^{1/4}\Theta^{1/4}
                    +\|(1-W)AQ\|_2+\|QC(1-W)\|_2 .
\]
The last two terms use the Hilbert–Schmidt norm.
They bound the integrated **absolute cell mass** change,
since averaging the wings in the inner cells first
leaves the array of \(J'\) unchanged. The proof integrates
over the independent reference pins before multiplying
by a return kernel. BY Section 4 makes this sum small
with bounded counts at \(\tau_*<3h_0\). For the larger
window BZ Sections 1–2 replace the first term by
\(2\delta+S(4a)^{1/4}\Theta_0^{1/4}\), paying the deletion
only in the estimate. These are the only inputs on
choice of cell counts. No control by total variation
of the full six-slice law is used.

On each \(W\)-rectangle choose a maximizing pair for
\(L(J'')\) from the compact box of \(Q\)-cell values
and lift it to the inner variables. Call this pair
\(f_{xy},g_{xy}\). Under \(J'\) the inner points
given their labels are independent and each depends
only on its own label and the pins. Cell averaging of
a test thus preserves cross covariance and decreases
its variance penalty. Consequently
\(L(J')=L(J'_{\rm cell})\). For the selected tests the
actual objective under \(J'\) also equals the one on
its array. The variance identity proving BY (3)
bounds both the optimum and **each fixed objective**
by a change of at most \(16 b\) for a measure change.
It follows that
\[
       0\le L(J)-q_J(f_{xy},g_{xy})\le32\eta(x,y).
\]
The same difference is at most \(5 Z\) since
\(|q_J|\le(2+2\rho)Z\) and \(L(J)\le2Z\).
Multiply the difference by \(Z\), using the first
bound for \(Z\le M\) and the second elsewhere.
On each rectangle the chosen pair is fixed, and
the integral of its true \(Z q_J\) there is at most
\(S(2t)\Delta\) by (3). Sum over rectangles. This proves
(5). Only the tested signed integral pays the rectangle
count. Multiplying the approximation error by the count
could invalidate the limit.

### 4. Order of the statement

At each fixed period and position, \(S(2t),S(2d)\le s\)
eventually. In (5) choose \(M\) for the tail, then the
accuracy and partitions, and send the cutoff to infinity
with the counts bounded at this accuracy. If
\(\Delta\to0\), take the accuracy arbitrarily small
and then the tail arbitrarily small. Equations (4)–(5)
give (2). Only the indicators of the selected pin
cells and tests constant on the corresponding inner
partition are needed in the sufficiency estimate.
The separate supremum in (1) avoids specifying these
cutoff-dependent cells.

The needed Wilson input is now a common \(0<\rho<1/2\)
for which the upper limit in cutoff of (1) is zero
at every position on each sufficiently late issued
\(P\), under one of the stated thermal hypotheses.
Use R552bx Section 2 for persistence under either cap.
With the remaining R552bs native hypotheses, take the
same outer return only after these fixed-period statements
and keep the later early-pin and delay limits. The
conditional exclusion is
\((0,\operatorname{arcosh}(1/(2\rho))/h)\).
The constants in (5) need not be uniform in \(P\).
A small error vanishing only as \(P\to\infty\) does not
meet this criterion.

### 5. A positive tensor test with a sixth-trace remainder

For a direct implementation work against Haar. Take any
finite orthonormal list of nonnegative functions with
disjoint supports on one slice, and let \(Q_0\) be its
projection. This need not be either partition in (5).
For \(l=a,b,c\) form the real entrywise nonnegative matrices
\(G_l\) of \(Q_0 K_l Q_0\) on this list. Set
\[
 s_l=S(6l)^{1/6},\qquad
 \delta_l=2[S(6l)-{\rm Tr}(G_l^6)]^{1/6}.
\]
Replace the six transfers in (1) by the corresponding
matrices. Sum the cyclic product of their entries with
the indicated tests on the labels, using the **unchanged**
normalizer \(S(2t)\). Denote the resulting supremum by
\(\Delta_0\). Then
\[
 | \Delta-\Delta_0 |
 \le \frac{8(1+\rho)}{S(2t)}
         (s_a s_b s_c)^2
           \left(\frac{\delta_a}{s_a}+
                 \frac{\delta_b}{s_b}+\frac{\delta_c}{s_c}\right).
                                                               \tag{7}
\]
No individual row normalization appears. The common
ground scalar can be restored in every factor of the
fraction without changing it.

First \(\|K_l-Q_0K_l Q_0\|_6\le\delta_l\) in Schatten
norm. Indeed bound this norm by twice
\(\|(1-Q_0)K_l\|_6\). The sixth power of the latter
is the trace of the cube of the complementary diagonal
block of \(K_l^2\). The sum of the two block cube traces
is at most \({\rm Tr}(K_l^6)\) by pinching, since
block averaging is the average of the operator and
its conjugate by \(2Q_0-1\), a contraction in the
Schatten three-norm. The retained block dominates
\((Q_0 K_l Q_0)^2\) in positive order, so its cube trace
is at least \({\rm Tr}(G_l^6)\) by eigenvalue order.

Expand the signed test into single-vertex products.
The absolute coefficients sum to at most \(4+4\rho\).
Every multiplication operator has norm at most one.
For fixed tests telescope the six kernels, using the
trace Hölder inequality with six Schatten six-norm
factors. Each duration occurs twice, giving (7)
before taking suprema. This works for coincident
durations as well. No square-root loss is applied
to the signed difference.

Finally the six compressed kernels really do have
the indicated label test. Given the six labels, the
six points have independent densities equal to the
squares of their basis functions by disjoint support.
The conditional means of \(f,g\) on each label preserve
the cross term and only improve the negative penalties.
This remains true when two labels coincide, because
the draws are independent. Pin means in \([0,1]\)
can be replaced at the maximum by indicators by
linearity in each pin weight. Conversely all such label
tests lift to functions constant on the supports.
Thus the supremum with compressed kernels is exactly
\(\Delta_0\). Positivity and disjointness are important
for this last assertion.

For a finite matrix check one can enumerate pin subsets.
For each pair the remaining signed objective is quadratic
in the \(f,g\) label vectors. Negative semidefiniteness
of that matrix is equivalent to no positive homogeneous
witness on the unit box. To bound a nonzero supremum
one can use a grid within coordinate error \(\zeta\).
Each difference changes by at most \(2\zeta\) and has
magnitude at most two. Thus add at most
\[
 8(1+\rho)\zeta\,
 \frac{{\rm Tr}(G_a G_b G_c G_c G_b G_a)}{S(2t)}
\]
to the grid maximum. Matrix and trace arithmetic errors
would still have to be enclosed separately.

At any fixed tolerance a list of bounded size through
cutoff exists under the thermal assumptions. Use the
common low-energy partitions of BY Section 4 in diagonal
reference, pulled back to Haar by multiplication by
\(\sqrt D\). Their functions are
\(\sqrt D\,1_i/\sqrt{\xi(i)}\) on the nonnull cells.
BY controls each fourth-norm projection error uniformly
since \(4l>\tau_N\) with a strict limiting margin.
Hence the sixth-norm error tends uniformly small as
the accuracy increases. By the reverse triangle inequality
the difference of \(s_l\) and \(\|G_l\|_6\) is at most
that error. The sixth powers are uniformly bounded, so
the displayed sixth-trace deficits become arbitrarily
small too. This is an existence and a posteriori error
statement. It supplies neither low-cost basis functions
nor the Wilson sign.

### 6. A control for the two indicators

Omitting both indicators changes the question even on
a finite positive transfer. For equal spacings write
\(T=K_a\) with eigenvalues \(x_i\ge0\). In a real
orthonormal eigenbasis let \(f_{ij},g_{ij}\) be the
matrix elements of the multiplication operators.
For \(x=x_i,y=x_j\) the unmarked six-step calculation
gives
\[
 \begin{split}
 S(6a)\mathbb E D_f^2
    &=\sum_{ij} f_{ij}^2(x^2+y^2)(x^2-y^2)^2 ,\\
 S(6a)\mathbb E D_f D_g
    &=\sum_{ij} f_{ij}g_{ij}\,xy(x^2-y^2)^2 .
 \end{split}
\]
Indeed the first difference uses twice the zero-lag
minus two-step pairing, and the second uses twice
the one-step minus three-step pairing. Symmetrize
in \(i,j\), including any zero eigenspace. Bounded
multipliers and the sixth trace give absolute convergence
by weighted arithmetic-geometric mean and Cauchy–Schwarz.
Hence the unmarked correlation coefficient is at most
\(1/2\) by \(2xy\le x^2+y^2\). Near-degenerate levels
can approach that threshold.

Now take a single reversible bit of stationary one
probability \(p=1/16\). At a stride use transition
\(zI+(1-z)\Pi\) with \(z=1/2\) and stationary projection
\(\Pi\). The unmarked ratio for equal nonconstant tests
is \(z/(1+z^2)=2/5\) and the unmarked inequality holds
for every pair at \(\rho=9/20\).
But at two one pins the conditional correlation on the
inner bits is
\[
 z\,\frac{(17/32)(15/32)}{(19/64)(45/64)}
                  =34/57>1/2 .
\]
The four fractions are the one- and two-step row
entries, using the determinant calculation of R552bz
Section 3. The two inner variances agree by reflection.
Thus using the indicator of state one at each of the two
pins and for both tests gives
a positive marked witness. The indicated pins have
positive six-step and original-ring mass. Taking finer
powers with eigenvalue \(z^{1/N}\) per elementary step
keeps the example at the same stride and every heat
trace at most two. This shows why testing only the
translation-averaged unmarked expression would be
insufficient. It is a transfer control outside Wilson.

### Source checks

In the isolated worktree the following commands displayed
the trace, table and pin conventions in the terminal.
Use the program notes directory as `N` and the relative
paths of the BY, BZ and CB notes as `FBY`, `FBZ` and `FCB`.

```sh
sed -n '34,97p;142,196p;284,318p' "$FBY"
sed -n '32,60p;190,216p' "$FBZ"
sed -n '46,87p;114,151p' "$N/YM-R552bt-thermal-hs.md"
sed -n '35,73p' "$N/YM-R552bs-short-angle.md"
sed -n '167,186p' "$N/YM-R552bx-thermal-overlap.md"
sed -n '395,437p' "$FCB"
```

## Not done / not checked

**GAP:** no running Wilson proof that (1) vanishes, no
short heat bound, and no efficient certified realization
of (7). No numerical run or continuum gap claim.

## Resume here

Check the rectangle sum in (5) and the exact unmarked
control. For a Wilson estimate, bound the signed quadratic
forms before taking absolute errors.
At 9/20 one pin already detects the bit. At 49/100
either pin alone passes and both together detect it.
See R552ce Section 1 for the exact one-pin comparison.
