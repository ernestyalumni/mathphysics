# YM-R428c K4e. Finite-step Wilson spin cutoffs and a first excitation in the window

## Result

Consider the four-dimensional Wilson SU(2) transfer
with temporal coupling t and spatial coupling s. Keep
the spatial mesh fixed. On a spatial cube \(L=12\) at
\(st=1/4\), take \(t=64,128,256,512,1024\) and
\(p=4t\). In all five cases the proposed bound gives
the following at twice-spin cutoff **J=5** on every
electric link, with all gauge and flux constraints.

* The absolute displacement of the scaled first gap
  \(t\log(\lambda_0/\lambda_1)\) is below
  \(5.120\,10^{-7}\). This also bounds the error of
  every ordered scaled rate in the original window
  from 0 to 8.
* The relative loss in the full period-p trace is
  below \(4.000\,10^{-9}\).
* The corresponding vacuum error
  \(t\log(\lambda_0/\mu_0)\) is below \(8.022\,10^{-12}\).

A separate variational estimate places the first excitation
inside that window uniformly for **all** \(L\ge3\),
\(0\le st\le1/4,\ t\ge64\). The error table itself is
a finite grid. This work compares two spectra and does
not evaluate the compressed spectrum.

J=5 means 91 states per link before gauge reduction.
By contrast the same test does not resolve that cutoff
at **isotropic** \(s=t=2.3898,\ p=6,\ L=12\).
There it first certifies \(10^{-6}\) at J=15 for the
rate window and J=14 for the full relative trace.
The projection here leaves the spatial integral exact.
R428c H and I give a different, often much sharper
route at isotropic coupling, including rational
approximations to spatial faces.

## Labels

**Reproduced** for the two arithmetic readers.
**Conjectured** for the paper argument subject to
source review. **Inconclusive** for the continuum
mass gap, for the value of the compressed gap and
for the cost of contracting the projected network.

## Evidence

### 1. Physical transfer and the marked link

Keep the spatial mesh fixed. Unless stated otherwise take
a periodic spatial cube of side \(L\ge3\), \(N=3L^3\)
and probability Haar measure. In the full gauge-invariant
space including all center fluxes write
\[
 h=e^{sM/2},\quad M=\sum_P X(U_P),\quad X=\chi_1/2,\quad
 T=hDh,\qquad A=\sqrt D\,h^2\sqrt D .
\]
The temporal coupling \(t>0\) defines the Wilson product
convolution D normalized to have constant eigenvalue one
per link. With i twice-spin put
\[
 d_i=i+1,\qquad a_i=I_{i+1}(t)/I_1(t),\quad
 L_i=-\log a_i,\quad \kappa=L_1.
\]
Here X is the scalar part of a unit quaternion. The
\(\chi_i\) are SU(2) characters with \(\chi_i(1)=d_i\).
The kinetic eigenvalue of D at fixed link labels is
the product of the \(a_i\). See R428c H and K3a for
this normalization and the Bessel identities. Use
\(a_{i+1}/a_i\) decreasing in i and \(a_i\le a_1^i\).
These follow also from the Riccati comparison in D
of this series.

T and A have the same positive spectrum with multiplicity
in each sector by reversing the factors of a Gram product.
Both are compact positive trace class. The top \(\lambda_0\)
on the full product belongs to the physical neutral space.
Indeed T has a strictly positive continuous kernel, with
a simple positive leading eigenvector invariant under
gauge, lattice and center symmetries. The corresponding
A vector is obtained by applying \(\sqrt D h\) and
normalizing. For a per-link cap J, put P equal to the
product of the projectors to \(i\le J\) and \(Q=1-P\).
We compare A with PAP on P. Equivalently, on T this
replaces D by DP while keeping the spatial potential
exact. All these projections preserve gauge and flux.

Choose one link e. Denote by \(P_i\) the orthogonal
projection to shell i on e, with one final bucket
\(P_m\) combining labels \(i\ge m\). Use \(m=32\)
in the comparison. In the following formulas i,j
run from zero to m inclusive and \(J<m\). The
letter M above denotes the spatial potential sum.
The arithmetic contract uses M for the integer m.

Let \(M_e\) be the four incident terms. By K4d §1
its shell blocks connect only adjacent **individual**
shells, each block of norm at most two. With \(C\)
the adjacency of the integer half-line starting at
zero, termwise expansion therefore bounds each
block of \(e^{s M_e}\) in norm by the corresponding
entry of \(\exp(2|s| C)\). The entries are
\[
 G_{ij}= I_{|i-j|}(4|s|)-I_{i+j+2}(4|s|)
                                  \qquad(i,j<m).
\]
To see this, on the whole line exponentiate the
two commuting shifts and group the terms of fixed
net displacement. The positive series is the
[Bessel series](https://dlmf.nist.gov/10.25).
Reflect paths crossing \(-1\) in their first visit
to that vertex to obtain the subtracted entry.
For a block ending in the high bucket, the triangle
inequality and telescoping give the upper
\[
 G_{im}=G_{mi}=\sum_{\ell=m-i}^{m+i+1} I_\ell(4|s|)
       \quad(i<m), \qquad G_{mm}=e^{4|s|}.
\]
For the last inequality use \(\|M_e\|\le4\).
The reflection term is kept **before** the tail sum.

### 2. Resting trace comparison and the two endpoint stars

Write \(Z_p=\operatorname{Tr}_{\rm phys} A^p\) for an
integer \(p\ge2\). Below \(\|\cdot\|_p\) denotes the
Schatten norm, so \(\|A\|_p=Z_p^{1/p}\). We need two
nonnegative matrices \(U^{W},U^{T}\) satisfying
\[
  \|P_i A P_j\|\le \lambda_0 U^W_{ij},\qquad
  \|P_i A P_j\|_p\le Z_p^{1/p} U^T_{ij}.                       \tag{1}
\]
Each entrywise improvement is valid before the sum.

Delete a set S consisting either of e or of both
endpoint stars and all plaquettes using those links.
Let \(A_R\) be the transfer on the remaining links.
Inserting constant functions on S embeds the resting
physical space into the full one. On this embedding
the compression of A dominates \(A_R\). Average the
missing exponential over the deleted links. Each
deleted plaquette has mean zero and Jensen gives a
factor at least one. Therefore
\(\|A_R\|\le\lambda_0\), also for the full resting
product, and \(Z_{R,p}\le Z_p\) on the physical spaces.

Replace only the missing spatial factors by one
while keeping all electric factors. Write the resulting
operator as
\[
 A_0=D_S\otimes A_R=V^*V,\qquad V=e^{sM_R/2}\sqrt D .
\]
The factors are understood on the appropriate links.
V preserves the individual labels of S and commutes
with every gauge and center symmetry. On each side
of \(A=V^* e^{s(M-M_R)} V\), restrict to a set of
S labels for \(P_i\) or \(P_j\). Restrict additionally
to any necessary constraints for a physical vector,
including the two endpoint inequalities below. These
projections commute with V. Between the two Vs the
four terms on e cost \(G_{ij}\). The extra deleted
terms in the two-star choice use no e and number
sixteen, so they cost at most \(e^{16|s|}\) and
preserve the marked shell. Factors restricting the
other S labels have norm one.

For W the squared outer norms are at most
\(\lambda_0\) times the supremum of the deleted
electric product allowed on that side. For T apply
Hölder with exponents \(2p,\infty,2p\). For any set
of allowed labels on S, the \(2p\)-th power of the
outer norm is bounded by
\[
              Z_p \sum_{\rm allowed\ S\ labels}
                   \prod_{e'\in S}d_{i_{e'}}^2 a_{i_{e'}}^p .
                                                               \tag{2}
\]
Indeed insert the vertex Haar average in the trace
of \(A_0^p\) on these labels. For a fixed gauge the
deleted link traces are products of endpoint
characters times the electric factors. Bound each
character by its dimension. The remaining twisted
trace is nonnegative, since cycling the electric
halves through the gauge twist gives a product of
whole positive Wilson kernels and positive spatial
weights. This uses the **integer** p. Its Haar
integral is \(Z_{R,p}\le Z_p\). The resulting sum
includes every possible intertwiner and bounds
multiplicity without a global representation cutoff.

For S consisting of e alone, the following outer
factors after normalization give the one-link estimate.
\[
 \begin{array}{lll}
 W:&w_i=\sqrt{a_i} &(i\le m),\\
 T:&w_i=\sqrt{a_i}\,d_i^{1/p}&(i<m),\\
 T:&w_m=\sqrt{a_m}\,[d_m^2(1+x)/(1-x)^3]^{1/(2p)},
                & x=a_1^p .
 \end{array}
\]
For the tail use \(a_{m+n}\le a_m a_1^n\),
\(d_{m+n}\le d_m(n+1)\) and sum the series.

For S consisting of both stars, on each of the
two disjoint sets of five other links the sum of
twice-spins is at least i, including at \(i=m\).
For W the maximum product of five \(a_j\)'s is
attained when the sum is i and all entries differ
by at most one, by the ratio monotonicity. After
the square root and the two endpoints, the extra
outer factor is
\[
             b_i=a_q^{5-l}a_{q+1}^{l},\qquad i=5q+l,
                       \quad0\le l<5 .
\]
For T, at one endpoint use \(d_j^2\le4^j\) to
bound the extra sum in (2) by
\[
 \sum_{n\ge i}\binom{n+4}4 (4x)^n
     \le\binom{i+4}4\frac{(4x)^i}{(1-4x)^5}
                  \qquad (4x<1).
\]
Indeed \(\binom{i+r+4}4\le\binom{i+4}4\binom{r+4}4\)
by the four factors. Take this upper to power \(1/p\)
for \(b_i\), allowing both endpoints. Set \(b_i=1\)
if \(4x\ge1\). Taking the better choice in each block,
the tables for (1) use
\[
            U_{ij}=G_{ij}w_iw_j
                         \min(1,e^{16|s|} b_i b_j).             \tag{3}
\]
In variant zero use only the first option. All inputs
to the final expression can be bounded upward, with the
Bessel difference treated as one positive quantity.

### 3. Spectral window and ordered ratios

Let \(F={\bf1}_{[r\lambda_0,\lambda_0]}(A)\), with
\(0<r\le1\). The two tests use \(r=1\) (W0)
and \(r=e^{-8/t}\) (W8), or a directed lower r.
Write \(h_i=\|P_i F\|\) only in this section. From
\(P_i F=P_i A F (A|_F)^{-1}\) on the window,
\[
 h_i\le1,\qquad r h_i\le\sum_j U^W_{ij} h_j .
\]
Start with all upper bounds one. If \(r>U^W_{ii}\)
one can move the diagonal term to the left and
update the upper bound by
\[
 H_i^{\rm new}=\min\left(H_i,\
       \frac{\sum_{j\ne i}U^W_{ij}H_j}{r-U^W_{ii}}\right).
                                                               \tag{4}
\]
Keep the previous value if the test fails. Any finite
number of simultaneous updates with upward roundings
is sufficient for a valid upper. Convergence of a
linear solve is unnecessary.

Put \(v=N\sum_{i>J}H_i^2\) and
\(c=N\sum_{i\le J<j}U^W_{ij}H_iH_j\).
Then \(\|Q F\|^2\le v\). For unit x in F, split Q
into orthogonal terms according to the first link at
which J is violated, as in K4d (9). At that link
insert \(P_i,P_j\) on the two sides of A. All the
other applied label restrictions are orthogonal
projections commuting with those two. Thus
\[
             |\langle Px,AQx\rangle|\le c\lambda_0 .
\]
For \(v<1\) the projection into P is injective on F.
Let \(\lambda_k\ge r\lambda_0\) and \(\mu_k\) be the
corresponding descending ordered values of A and PAP.
The argument works in the full physical list or a
chosen sector list, with \(\lambda_0\) in the threshold
always the full vacuum. The resulting bound is
\[
     0\le 1-\mu_k/\lambda_k
      \le y=\min\left(v,\
             \frac{(1-r)v^2/4+c}{(1-v)r}\right).              \tag{5}
\]
To prove the first upper, write G for the projection
onto a span through k of eigenvectors of the list,
starting with its largest. For a unit x in G,
\(A\ge\lambda_k G\) on that sector and
\(\|GPx\|\ge\|Px\|^2\). Use min–max on the image of G.
For the second upper let
\(D_*=G(A-\lambda_k)G\), a positive operator bounded by
\((1-r)\lambda_0\), and \(R=GQG\) with \(\|R\|\le v\).
Then
\[
\begin{aligned}
 \langle Px,(A-\lambda_k)Px\rangle
 &=\langle x,D_*x\rangle-\operatorname{Re}\langle Rx,D_*x\rangle
                   -\operatorname{Re}\langle Px,AQx\rangle\\
 &\ge-\tfrac14\langle Rx,D_*Rx\rangle-c\lambda_0
 \ge-\lambda_0((1-r)v^2/4+c).
\end{aligned}
\]
The first inequality completes a square. Divide by
\(\|Px\|^2\ge1-v\) and then by \(\lambda_k\ge r\lambda_0\).
This proves (5). For any level in the window,
\[
 0\le t\log(\lambda_k/\mu_k)\le t y/(1-y).
\]
The same upper applies to the **absolute** difference
of the two vacuum-normalized scaled rates, since their
errors relative to the uncompressed values have the
same sign before subtraction. The spectrum being
approximated includes the full ground level in W0.

### 4. Heat traces at integer periods

For even \(p\ge2\) put
\[
 f_i(l)=\frac{\|P_i A^l\|_{p/l}}{Z_p^{l/p}},
                       \qquad 0\le l\le p/2 .
\]
Use the operator norm at zero. Hölder after one step
and (1) give an update for upper bounds, starting at one,
\[
 b_i(l+1)=\min\left(1,\sum_j U^T_{ij} b_j(l)\right).
\]
The cap one follows from the Schatten ideal property.
This use of b is distinct from the factors in (3).
Set \(H_i=b_i(p/2)\), \(D_i=b_i(p/2-1)\). In particular
\(f_i(p/2)^2=\operatorname{Tr}(P_i A^p)/Z_p\).
Define
\[
 v=N\sum_{i>J}H_i^2,\qquad
 c=N\sum_{i\le J<j}U^T_{ij}\min(H_iD_j,D_iH_j).
\]
We claim
\[
       0\le 1-\frac{\operatorname{Tr}(PAP)^p}{Z_p}
              \le\min(1,pv,v+pc).                             \tag{6}
\]
All traces are physical and the power is taken **after**
the compression. Interlacing gives the sign. The estimate
\(pv\) follows from the scalar tangent of \(x^p\) on
the full eigenvectors applied to \(A^{1/2}P A^{1/2}\).
This operator has the same nonzero eigenvalues as PAP.
The derivative term is \(p\operatorname{Tr}(Q A^p)\),
and the commuting projection union bounds this by \(pvZ_p\).

For the other estimate, for each unit eigenvector x
with eigenvalue \(\lambda\) apply the same scalar tangent
at \(\lambda\) to the measure of Px in PAP. The result is
\[
 \langle Px,(PAP)^p Px\rangle\ge
 \lambda^p\|Px\|^2-p\lambda^{p-1}
                      \operatorname{Re}\langle Px,AQx\rangle .
\]
The last sum after removing p is the real part of
\(\operatorname{Tr}(A^{p-1}P A Q)\). Split Q at the
first offending link and split the two marked labels
as in §3. In each term cycle the outer power into
the two powers \(p/2,p/2-1\) on opposite sides of
the projected block. The three Hölder indices have
reciprocals \(1/2,1/p,1/2-1/p\). The surrounding
projections commute with the marked \(P_i,P_j\) and
can be dropped from the respective norms. Thus each
term normalized by \(Z_p\) is bounded by
\(U^T_{ij}H_i D_j\), or by \(U^T_{ij}D_i H_j\) with
the other split. The smaller of these applies to
that individual term. This proves (6). Keeping the
one-step off-diagonal factor in c matters as the
lattice time step shrinks.

All fluxes are retained. Each sector loses a nonnegative
absolute trace. A small full relative loss bounds the
total variation change in normalized flux weights, with
no assertion about a relative error for a rare sector.
The thermal trace is unnormalized by the leading
eigenvalue in (6). A cost at periods p and \(2p\)
would require the corresponding two trace comparisons.

### 5. Why W8 covers the first excitation as time steps shrink

This section is an independent upper-gap argument. For
all the stated spatial sizes,
\[
  0\le st\le1/4,\quad t\ge64
  \quad\Longrightarrow\quad
          t\log(\lambda_0/\lambda_1)<8 .                        \tag{7}
\]
Indeed the trial will be neutral. No drift theorem or
prior gap estimate is used.

**Control of the plaquette mean.** Let \(\psi\) be
the unit T vacuum, \(f=\sqrt D h\psi/\sqrt{\lambda_0}\)
the unit A vacuum. Write
\(m_1=\langle\psi,\chi_1(U_P)\psi\rangle\) for one
plaquette. Symmetry makes this common to all P.
Consider the real function
\[
        F(z)=\log\|e^{zsM/2}D^{z/2}\|^2,\qquad z\ge0
\]
on the full product. It is convex by the three-lines
inequality, since imaginary powers appear only as
unitaries on the two ends of the operator. One may
test matrix elements first, using strong continuity
on the boundary at zero. At positive real z the map
inside is norm analytic locally, by the bounded
multipliers and exponential damping of the electric
logarithm. The simple top singular value at one gives
\[
 s N m_1/2-\langle f,(-\log D) f\rangle
       = F'(1)\ge F(1)-F(0)=\log\lambda_0\ge0 .                 \tag{8}
\]
For the derivative differentiate the squared singular
value at the two unit singular vectors. The last
inequality follows by the constant A trial and Jensen.
The link probability of a nonzero spin in f is therefore
\(q_f\le s m_1/(2\kappa)\), by symmetry.

Since \(\psi=h\sqrt D f/\sqrt{\lambda_0}\), remove the
four incident magnetic factors in h. The remaining map
has norm at most one after division by \(\sqrt{\lambda_0}\)
by §2, and at most \(\sqrt{a_1}\) on nonzero e labels.
It preserves the labels on e. Restoring the removed
factors changes the vector norm by at most \(e^{2s}-1\)
in the sense of a bound on the norm of the difference.
Thus the corresponding \(q_\psi\) obeys
\[
 m_1\le 2\sqrt{q_\psi}
       \le 2\sqrt{a_1 s m_1/(2\kappa)}+2(e^{2s}-1).
                                                               \tag{9}
\]
The first inequality is the shell calculation of K4d §6.

For the numerical constants, \(a_1'=1-3a_1/t-a_1^2>0\),
as the derivative of the mean of X is its variance.
Consequently \(\kappa\ge \operatorname{arsinh}(3/(2t))\).
For \(w\ge0\) one has \(e^{-w}\sinh w\le w\), giving
\(a_1/\kappa\le2t/3\). Also \(a_1\ge1-3/(2t)\):
at positive values of this comparison curve the
Riccati right side evaluated on it exceeds its
derivative by \(3/(4t^2)\), and the curve starts
below \(a_1\). For (7), equation (9) implies
\[
               m_1\le\sqrt{m_1/3}+2/(2t-1),
                  \qquad m_1<3/8 ,
\]
since the difference on the left after subtracting
the square root is increasing from \(3/8\) onward
and already exceeds \(2/127\) there. In the limit
\(t\to\infty\), (9) gives \(\limsup m_1\le1/3\)
uniformly over the spatial sizes and \(st\le1/4\).

**A marked correlation with four temporal kernels
replaced.** Write \(\chi=\chi_1(U_P),\ \Phi=h\psi\).
Split \(D=D_P D_R\) into its four factors on the
square and the product on the other links, so that
\(D_R\) acts by the identity on the square. Set
\[
 \gamma=\langle\Phi,D_R\Phi\rangle/\lambda_0,\quad
 b_R=\langle\Phi,\chi_2(U_P)D_R\Phi\rangle/\lambda_0,\quad
 b=\langle\psi,\chi_2(U_P)\psi\rangle .
\]
Then \(\gamma\le e^{13s}\): delete the square's four
links, affecting its face and the twelve distinct
neighbors sharing an edge. The kinetic operator on
these four links is already the identity in \(D_R\).
The two remaining multipliers from the deleted terms
cost at most \(e^{13s}\) in norm together. The remaining
transfer is the resting transfer tensored with an
identity. Apply the resting vacuum comparison.

We claim \(b,b_R\ge0\). For b apply the rotated
argument of K4d §6 to the Wilson integral. For \(b_R\)
start with
\[
 \operatorname{Tr}_{\rm phys}
    (h\,\chi_2(U_P) D_R h\,T^{n-1})/
                           \operatorname{Tr}_{\rm phys}T^n
\]
at \(n\ge3\). Approximate the four identity convolutions
at this single old-time step by identical heat kernels
of positive small time. Insert the gauge projector on
every step before changing the transfer direction. In
the integral, each of the four selected temporal faces
has a positive replacement with nonnegative character
coefficients. Take one spatial axis of P as new time.

Two replacements cross the same new time step as
the marked square. The other two change the within-slice
weights on the two slices bounding that step by the
**same** positive multiplier R, namely the ratio of
the replacement to the original temporal weight in
the corresponding position. The two links of P in the
other spatial direction are at opposite ends of the
new step, which is why the two ratios coincide.
Relative to the unmodified new transfer \(h'D'h'\)
the marked factor is \(R h' D'_{\rm mark} h' R\).
Its crossing weights include the other two replacements
and the one factor \(\chi_2 e^{sX}\). Each has nonnegative
character coefficients, using fusion and \(s\ge0\).
The factor is therefore positive semidefinite and
the other steps form a power of the same unmodified
positive transfer. The trace is nonnegative.
Return to the original time direction and take the
strong limit of the four heat convolutions to identity.
The other power is trace class and the marked operators
are uniformly bounded at fixed volume. Finally
\(n\to\infty\) gives \(b_R\ge0\) by simplicity of the
top. This positivity argument needs a matched pair
of changed spatial factors after rotation.

**Variational quotient.** Use \((\chi-m_1)\psi\),
with squared norm \(1+b-m_1^2\). Its energy under
\(1-T/\lambda_0\) is
\[
 \frac1{2\lambda_0}\int \Phi(x) D(x,y)\Phi(y)
                          \big(\chi(x)-\chi(y)\big)^2\,dx\,dy .
\]
At fixed square-link values on the two faces, bound
the cross term in the other variables by the arithmetic
mean of the two diagonal terms in the positive
\(D_R\) form. The square difference is nonnegative.
Then \(D_P\chi=a_1^4\chi\) and
\(D_P\chi_2=a_2^4\chi_2\) by the four convolutions.
Using \(\chi^2=1+\chi_2\) gives an upper on the energy
\[
         (1-a_1^4)\gamma+
                    (1-2a_1^4+a_2^4)b_R/2 .                    \tag{10}
\]
By the Bessel recurrence \(a_2=1-4a_1/t\).
For \(t\ge64\), \(1-a_1^4\le6/t\) and
\(1-2a_1^4+a_2^4\le-4/t+120/t^2<0\), using the lower
bound on \(a_1\) above. Thus
\[
 t(1-\lambda_1/\lambda_0)
 \le \frac{6 e^{13/(4t)}}{1-(3/8)^2}
 \le \frac{6\cdot256\cdot64}{243\cdot55}<7.36 .
\]
Since \(-\log(1-z)\le z+z^2/(2(1-z))\),
the scaled log gap is at most
\(7.36+7.36^2/[2(64-7.36)]<8\), proving (7).
The same trial and (9) give an asymptotic upper
\(27/4+o(1)\) for the scaled gap in this range.
An upper bound alone does not imply a positive gap.

### 6. Numerical controls and reproducibility

The comparison was registered at `630cd047` and the two
readers frozen at `fca05efc`. At the start of case 16
the primary implementation stopped on a tiny
positive ladder entry. The interval for its ceiling
in units of \(10^{-24}\) contained both zero and one.
At `487b7a9e` we used strict positivity for \(s>0\)
from the direct path in the ladder. When the upper
endpoint is at most one unit and positive, the ceiling
is then exactly one. No other endpoint was relaxed.
The second reader and the contract were unchanged.
All 73,248 records of the original prefix agree byte
for byte with the replay prefix.

The producer uses backward rational Bessel ratios
starting with the interval \([0,1]\) for the ratio
after index 2048 and the recurrence from H. Products
are enclosed at scale \(10^{100}\). The ladder uses
the positive Bessel series through index 150. The
remaining term ratios are bounded by
\(64/151^2<1/2\), so another copy of the last term
bounds the omitted tail. Ordinary exponentials use
the directed method of K4d §7. The decimal initial
guess for integer powers is certified by testing
both adjacent integers with exact powers. All rounded
inputs in (3) are upper bounds. The threshold r
is rounded down. Every sum in (4) or the T update
is rounded up after combination. The arithmetic
decisions in (5)–(6) use exact rational expressions
before the final display rounding. In T monotonicity
of the star-factor formula in the upper x is used
only for \(4x<1\). Otherwise it is disabled.

The independent Claude Sonnet reader used the
positive Bessel series directly even for high t,
160-digit elementary evaluations and fixed-point
integer recursions. It checked roots by integer
powers and can stop a T update at an exact fixed
point. It reproduced all 238,056 registered records.

| Quantity | Matching rows |
|---|---:|
| Elementary electric and scalar inputs | 1,716 |
| Magnetic ladder and high bucket | 29,172 |
| Block comparisons | 175,032 |
| Amplitudes | 10,296 |
| Error triples | 19,968 |
| First passing cutoffs | 1,872 |

The checks detected a missing reflection at the
ladder boundary, one endpoint in place of both,
a deleted high bucket, a wrong adjacent time,
a missing p and the admission of an undefined
error as a passing value. All five registered
predictions held. The star comparison strictly
improved 74 W0, 180 W8 and 69 T cutoff decisions.
At \(s=0\) the vacuum comparison was exact, and
the W8 losses vanished beyond the last potentially
included free spin. The thermal test retained a
nonzero error bound.

Here are the absolute scaled W8 rate and relative T
trace upper bounds at \(st=1/4,\ p=4t,\ J=5\),
rounded further upward. T here denotes the thermal
test, not the symmetric transfer.

| t | W8, L=6 | T, L=6 | W8, L=12 | T, L=12 |
|---:|---:|---:|---:|---:|
| 64 | \(4.687\,10^{-8}\) | \(3.583\,10^{-10}\) | \(3.750\,10^{-7}\) | \(2.866\,10^{-9}\) |
| 128 | \(5.531\,10^{-8}\) | \(4.272\,10^{-10}\) | \(4.425\,10^{-7}\) | \(3.418\,10^{-9}\) |
| 256 | \(6.011\,10^{-8}\) | \(4.668\,10^{-10}\) | \(4.809\,10^{-7}\) | \(3.735\,10^{-9}\) |
| 512 | \(6.268\,10^{-8}\) | \(4.881\,10^{-10}\) | \(5.014\,10^{-7}\) | \(3.905\,10^{-9}\) |
| 1024 | \(6.400\,10^{-8}\) | \(4.991\,10^{-10}\) | \(5.120\,10^{-7}\) | \(3.993\,10^{-9}\) |

At \(t=2.3898,\ p=6,\ L=12\), the first sufficient
cutoffs at \(10^{-6}\) illustrate the role of the
spatial coupling.

| Spatial s | W0 | W8 | T |
|---:|---:|---:|---:|
| 0 | 0 | 1 | 2 |
| .01 | 2 | 3 | 3 |
| .04 | 2 | 4 | 4 |
| 2.3898 | 14 | 15 | 14 |

These W8 entries concern a specified rate window
whose inclusion of the first excitation at this t
is not implied by (7). In particular the W8 entry
at isotropic coupling is not a bound on an unknown
gap outside that window. At \(u=st=4\) on the
five high-t controls at \(L=6\), W8 required J=12
under this test. A failed comparison is inconclusive
about the actual error.

From `ledger/evidence/YM-R428c/stepcap` keep the sibling K4d
reader in place and set OUT to a separate existing
absolute directory. Keep assertions enabled.

```sh
python3 -I -B stepcap.py create "$OUT" > "$OUT/producer.txt"
python3 -I -B independent.py > "$OUT/independent.txt"
python3 -I -B stepcap.py verify "$OUT" > "$OUT/verify.log"
HASHFILE="$PWD/results.sha256"
(cd "$OUT" && sha256sum -c "$HASHFILE")
```

## Not done / not checked

Sol checked the one-link comparison, projected
tangents, the squared-v refinement, convexity
argument and modified rotated transfer on paper.
The two-star variant, final presentation and all
dependencies require full independent review. Only
the comparison arithmetic has a second reduction.
None of these tests takes the spatial lattice spacing
to zero. A fixed-link Hilbert dimension does not
give a fixed global rank, nor control the subsequent
choice of tensor bond dimension.
