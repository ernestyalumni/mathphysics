# YM-R428c K2. A volume-independent fourth-order remainder for the physical gap

## Result

Use the continuous-time SU(2) rotor Hamiltonian of R100 and
K1 at `101f71bf`. Fix the spatial mesh and an **even periodic
cubic side \(L\ge6\)**. Write \(u=bB\), so that the
dimensionless Hamiltonian on the full gauge-invariant space is
\(BH=K-uM\), with electric edge cost \(k_i=i(i+2)/2\) at
twice-spin i and M the sum of fundamental spatial half traces.
Let \(\Delta_L\) be the gap of H above its simple vacuum.

**Proposed theorem conditional on K1.** For all
\(|u|\le1/50\),
\[
 \boxed{\displaystyle
 \left|B\Delta_L-6+\frac{71}{840}u^2\right|
                \le120.30\,|u|^4 .}                             \tag{1}
\]
The constant does not grow with L. At \(u=1/256\) the tighter
endpoint calculation gives
\[
                 5.9999986825004013\le B\Delta_L
                                \le5.9999987380376381 .
\]
The signed test below gives \(B\Delta_L<6\) throughout
\(0<|u|\le0.026\). The difference from the free value can
therefore be established at nonzero coupling uniformly in
these spatial sides. A separate two-sided estimate covers
\(|u|\le1/8\) with a larger fourth-order constant.

R100 derived the quadratic coefficient and a volume-dependent
remainder by ordinary perturbation theory. The present argument
uses the ground logarithm **before** reducing the excitation
equation. The remainder estimate is on the vacuum-subtracted
problem. No limit in the spatial lattice spacing is taken.

## Labels

**Conjectured** for the theorem and its dependence on K1.
**Reproduced** for two exact arithmetic implementations.
**Inconclusive** for a continuum gap.

## Evidence

### 1. Resolvent on the physical quotient

Use K1's Fourier trace norm \(\mathcal A\), black-to-white
orientation and projection \(\Pi\) removing the Haar constant.
All functions in the rest of the argument are physical. The
projected drift acting on nonconstant blocks is
\[
 \mathcal L(u)=(I+\mathcal B(u))K,\qquad
 \mathcal B(u)=-\Pi\Gamma(g(u),\cdot) K^{-1}.
\]
In this formula the inverse acts on the input before applying
the derivative. With \(g(u)=\sum_{n\ge1}u^n g_n\), K1 equations
(4) and (6) give **coefficientwise** bounds
\[
 \|\mathcal B_n\|_{\mathcal A\to\mathcal A}\le d_n,\qquad
 D(w)=\sum_{n\ge1}d_n w^n
       =1-\sqrt{1-\tfrac83w+\tfrac5{18}w^2},
 \qquad d_1=4/3,\quad d_2=3/4 .                                 \tag{2}
\]
All \(d_n\) are nonnegative. A bound on the norm at one real
coupling would not suffice to extract the even series below.

Let P be the spectral projection of K onto the electric
energy-six band. Each of its \(N=3L^3\) basis vectors
\(\chi_p\) is the unscaled trace of a spatial square. Every
nonempty physical support contains a cycle. Its total
twice-spin is even by summing the incident parity at all black
vertices. Total four requires a fundamental four-cycle, which
is elementary for the stipulated sides. It has a unique
invariant at each incident vertex. Every other nonconstant
state has energy at least nine. This last claim uses
\(k_i\ge3i/2\) and total twice-spin at least six. It also
covers winding and nonneutral states. The exclusion of side
four here is substantive because straight winding loops there
belong to energy six. Write \(Q=\Pi-P\).
All these projections have block norm one. On P the
\(\mathcal A\) norm is exactly four times the coefficient
\(\ell^1\) norm since the plaquette labels are distinct and
each unscaled character has norm four.

Take \(e=0\) or 1 and \(0\le z\le6+e\), with
\(c=(3-e)/9\). For \(D(|u|)<c\) the inverse of
\[
        R_Q(z,u)=I_Q-zK_Q^{-1}+Q\mathcal B(u)Q
\]
exists on \(Q\mathcal A\), with norm at most
\(1/(c-D(|u|))\), by the diagonal electric inverse and a
Neumann series. For positive z in this range, the excitation
equation reduces to
\[
 \begin{split}
   (z-6)v&=\mathcal W(u,z)v,\quad v=Pf,\\
   \mathcal W(u,z)
    &=6\left[P\mathcal B P
     -P\mathcal B Q R_Q(z,u)^{-1}Q\mathcal B P\right].             \tag{3}
 \end{split}
\]
Indeed solve first for \(K_Q Qf=-6R_Q(z,u)^{-1}Q\mathcal B P v\).
Thus a nonzero solution cannot have \(v=0\). All true
physical excitations in this interval produce solutions by
K1's regularity argument.

Conversely a solution of (3) reconstructs f with K norm
finite. In the equation before \(\Pi\), the difference
\((K-\Gamma(g,\cdot))f-zf\) is a scalar h. Replace f by
\(f+h/z\), then multiply by \(e^g\) to get a physical
eigenfunction of \(BH\) at \(E(u)+z\), where E is the
ground energy. This proves the needed correspondence for
positive z. It does not assert self-adjointness in the
Fourier norm and uses no spectral equivalence at zero.

### 2. Exact quadratic term

Let \(P_m\) denote the full electric projection at energy m,
including the vacuum at zero. Write \(W_m=PM P_m M P\).
In this section I is the identity on P, J the all-ones matrix
and G the adjacency matrix of plaquettes sharing a link. Each
plaquette has twelve such neighbors. The R100 decomposition is

| m | \(W_m\) |
|---:|---|
| 0 | \(J/4\) |
| 9 | \((12I+G)/16\) |
| 12 | \(((N-14)I+J-G)/4\) |
| 13 | \(3(12I+G)/16\) |
| 16 | \(I/4\) |

To check the entries, an identical square gives the constant
and its adjoint loop. Two different faces with a shared edge
give the six fundamental links of their perimeter and label
zero or two on the common link. The scalar component of
\(\chi_p\chi_r\) on that link is half the perimeter character,
by the fundamental Haar integral. The squared weights are
\(1/4,3/4\) before the factor \(1/4\) from M. With no common
edge, the pair has eight fundamental links and squared norm
one before that factor. For off-diagonal entries the two
paths meet either through the common vacuum or through the
same product of distinct faces in the reversed order.
Indeed a nonempty closed set of at most four distinct faces
is impossible since every other face can cover at most one
edge of the first. This rules out a second unordered pair
with the same sign signature. Disjoint links can still meet
at a vertex, a multiplicity addressed below.

Write \(V_n=\mathcal B_n K\). Since \(g_1=M/6\), between
nonconstant electric energies m on input and k on output
the multiplier of the corresponding M block in \(V_1\) is
\(-(6+m-k)/6\). There is no \(PMP\) by parity. The second
ground-log term satisfies
\[
 K g_2=\tfrac1{72}\Pi\Gamma(M,M).
\]
The operator of multiplication by \(\Gamma(M,M)\) is the
double commutator \([M,[K,M]]=2MKM-M^2K-KM^2\).
Its Haar constant is \(12\langle M^2\rangle=3N\).
The two terms involving the electric six cancel in
\(P\Gamma(g_2,\cdot)P\), leaving multiplication by \(K g_2\).
Consequently
\[
 PV_2P=\frac N{24}I+\sum_m\frac{6-m}{36}W_m.
\]
Expanding (3) through degree two gives
\[
 \mathcal W_2(z)=PV_2P-
           \sum_{m=9,12,13,16}\frac{m(12-m)}{36(m-z)}W_m.
\]
At z=6, the combined multiplier of each \(W_m\) is
\(1/(6-m)\), also for the vacuum term. The identity
\((6-m)^2+m(12-m)=36\) gives this directly. Thus
\[
 \mathcal W_2(6)=\frac N{24}I+\sum_m\frac{W_m}{6-m}
          =-\frac{11}{840}I-\frac1{168}G.                        \tag{4}
\]
The volume term and the off-diagonal J contributions both
cancel. The column sum norm in (4) is \(q=71/840\).
The uniform plaquette vector has eigenvalue \(-q\).
In particular the spectral and Fourier normalizations agree
with R100. This derivation accounts explicitly for the
ground-state change of variables.

For \(0\le z\le6+e\),
\[
 \|\mathcal W_2(z)-\mathcal W_2(6)\|_1\le H_e |z-6|,\qquad
 H_e=\sum_{m=9,13,16}
       \frac{|m(12-m)|\,\|W_m\|_1}{36(m-6)(m-6-e)}.                \tag{5}
\]
Here the column norms are \(3/2,9/2,1/4\). In particular
\(H_0=7171/44100,\ H_1=2621/11340\). The extensive
energy-twelve matrix disappears from this difference.

### 3. The first-order couplings to the rest of the spectrum

A sharper remainder uses
\[
   \|P\mathcal B_1 Q\|\le a=1/24,\qquad
   \|Q\mathcal B_1 P\|\le b=9/8.                                \tag{6}
\]
Use the following data for one component of \(M\chi_p\)
in a fixed intermediate **label**, with coefficient matrix C
in K1's convention. Each C has rank one because the input
plaquette matrices are rank one and the product is compressed
on each side by a fixed joint fusion projection. The adjoint
case comes from one repeated square. The squared Hilbert
norms just computed give the matrix norms by
\(\|C\|_1=\|C\|_{\rm op}=\sqrt{d_\alpha}\|f_\alpha\|_2\)
for this rank-one component. The last column bounds how many
plaquettes p can produce a given nonconstant label.

| m | \(d_\alpha\) | \(\|C\|_1\) | Number of p |
|---:|---:|---:|---:|
| 9 | 64 | 2 | 2 |
| 12 | 256 | 8 | 2 |
| 13 | 192 | 6 | 2 |
| 16 | 81 | 9/2 | 1 |

For the return, \(P\mathcal B_1Q=-PMQ/6\). By orthogonality
the functional defined by this component of \(M\chi_p\)
on an arbitrary incoming block Y is bounded by
\(\|C\|_{\rm op}\|Y\|_1/d_\alpha\). Multiply by four for the
output character norm and by the number of possible p.
The four bounds for \(PMQ\) are \(1/4,1/4,1/4,2/9\).
Take their maximum since inputs have the sum norm.
The incoming Y can have any rank, which covers the possible
vertex multiplicity when a pair of squares meets at a vertex.

For the forward direction the multiplier is
\(-(12-m)/36\) on the corresponding M component, including
\(K^{-1}P=P/6\). At m=9 and 13 there are twelve contributions
per input plaquette, and at m=16 one. Divide by four for the
input norm. The bounds are \(1/2,1/2,1/8\), with zero at 12.
Their sum proves (6).

### 4. Even remainder with a uniform radius

On positive a-bonds from v apply the center sign
\((-1)^{\sum_{b<a}v_b}\). Equivalently use those same signs
on the black-to-white coordinates since inversion preserves
the center. The cochain is periodic at even L. It preserves
K and negates M. It sends \(g_n\) to \((-1)^n g_n\) by the
recursion in K1. The derivative, removal of constants and
electric projections commute with its simultaneous action.
It acts as \(-I\) on P. Equation (3) is therefore even in u
as an operator on P for every fixed z in the stated domain.

Write \(A_0=d_1-a,\ B_0=d_1-b\). For \(0\le z\le6+e\)
the Taylor coefficients of (3) have norm majorant
\[
 F(w)=6\left[D(w)+
    \frac{(D(w)-A_0w)(D(w)-B_0w)}{c-D(w)}\right].                \tag{7}
\]
Indeed the unperturbed Q inverse has norm at most \(1/c\).
Expand its perturbation in a Neumann series. The two exterior
blocks use (6) at first order and (2) at each higher order.
The inner blocks use (2) throughout. The coefficients of (7)
are all nonnegative. This argument on operator norms does not
interchange an unsummed Taylor series with a volume limit.
As a control use \(a=b=d_1\) in the same formula.

The second majorant coefficient is \(F_2=6(d_2+ab/c)\).
For \(0<T<u_*\) with \(D(T)<c\), let
\[
 G(T)=\frac{(F(T)+F(-T))/2-F_2 T^2}{T^4},\qquad
 C(T)=\frac{G(T)+q H_e}{1-H_e T^2},                              \tag{8}
\]
the latter when \(H_eT^2<1\). At \(t=|u|\le T\), evenness
and the positive Taylor majorant give
\[
 \|\mathcal W(u,z)-u^2\mathcal W_2(6)\|_1
          \le G(T)t^4+H_e t^2|z-6|.                             \tag{9}
\]
The same bound holds if a larger G is used. In particular the
calculation uses outward estimates at T rather than a truncated
value of the majorant at t.

### 5. Which eigenvalue is enclosed

There are two bracketing rules. Put \(z_\pm=6-qt^2\pm C(T)t^4\).

* For e=0 require \(C(T)T^2<q\). Then \(z_+\le6\)
  and \(z_->0\), since \(T<u_*<0.4\).
* For e=1 require \(qT^2+C(T)T^4<1\). Then
  \(5<z_-\le z_+<7\).

For the lower bound take any genuine physical excitation with
\(0<z<6\). Either rule admits (3). By (4), (9) and the
induced column norm,
\[
 6-z\le q t^2+G(T)t^4+H_e t^2(6-z).
\]
Rearrangement gives \(z\ge z_-\). This argument applies to
the whole physical quotient. If its component in P vanished,
the Q inverse would already force the excitation to vanish.
Every energy at or above six satisfies the lower bound as well.

For the upper bound use the one-dimensional line of invariant
plaquette vectors, spanned by the uniform sum. Cubic symmetries
and translations permute the character basis transitively.
The magnetic action and the K1 recursion are invariant, so
\(\mathcal W(u,z)\) preserves this line. For real u and real z
its eigenvalue on the line is real and continuous, since the
full construction preserves real functions. Denote it by w.
For either endpoint \(z_\pm\), (9) implies
\[
 |w(u,z_\pm)+qt^2|\le
 G(T)t^4+H_e t^2(qt^2+C(T)t^4)\le C(T)t^4.
\]
Consequently \(6+w(u,z)-z\) has opposite weak signs at the
two endpoints. Some positive z between them solves (3) and
gives a physical excitation by Section 1. This supplies the
upper bound on the **first** gap without a uniform separation
of nearby momenta or a self-adjointness claim in the Fourier
norm. It does not prove that the exact first excitation at
every nonzero coupling has zero momentum.

Combining the bounds proves the claimed estimate with C(T)
for all \(t\le T\). All constants in (2)–(9) are independent
of L. In particular the uniform \(O(u^4)\) statement is about
the first gap, without a separate claim of a volume-independent
analytic radius for each labeled momentum eigenvector.

### 6. Directed values and independent reduction

The design was frozen at `925d8f10` and all three programs at
`13c3bd80`. The first reader computes the double commutator
and return contribution separately. The independent arithmetic
uses the ordinary second-order expression of R100.
One reader uses the quadratic recursion in K1 and clears the
denominator in (7), while the other expands the square root
binomially and divides the series. Both compute 64 coefficients
for both variants at e=0,1. With (6) at e=0 the first four
positive-order majorant coefficients are
\(8,171/32,201/8,15259/128\). Only the even terms contribute
to the error. The calculation checks the constant term and
the slope in N of the affine matrix entries separately. Its
formal N=0 input is an algebraic test and describes no lattice.

For numerical evaluation of (8) the square root in (2) is
rounded down at \(10^{-70}\) for \(w=T\) and \(w=-T\).
This supplies an upper bound on F at both arguments. Indeed
the derivative of (7) with respect to D is
\[
    6(c-A_0 w)(c-B_0 w)/(c-D)^2>0
\]
since \(D(T)\ge d_1T\) and the checked upper is below c.
All subtractions and decisions use exact rationals after
that rounding. In particular the coefficient removed in (8)
is exact. The K1 spectral lower is checked separately.

| Bracket | Largest accepted grid T without (6) | Largest accepted grid T with (6) |
|---|---:|---:|
| e=0, strict decrease | 0.010 | 0.026 |
| e=1, two-sided error | 0.115 | 0.142 |

| T | e | C(T) upper with (6) | Lower at T | Upper at T |
|---:|---:|---:|---:|---:|
| 1/256 | 0 | 119.266 | 5.9999986825004013 | 5.9999987380376381 |
| 1/100 | 0 | 119.492 | 5.99999035270478 | 5.99999274253332 |
| 1/50 | 0 | 120.299 | 5.99994694267092 | 5.99998543828147 |
| 1/40 | 0 | 120.912 | 5.99989994160011 | 5.99999440363799 |
| 13/500 | 0 | 121.052 | 5.99988754444439 | 5.99999817936513 |
| 1/10 | 1 | 445.306 | 5.95462419556849 | 6.04368532824103 |
| 1/8 | 1 | 803.118 | 5.80260565783375 | 6.19475297311863 |

The displayed endpoints use the unabridged registered C(T)
with outward reporting. Equation (1) rounds the constant up
again. A failed comparison outside these grid intervals does
not establish a spectral crossing.

All six predictions held and all 1,187 records agreed between
the Codex implementation and the two separate Claude Sonnet
readers. Fault tests rejected the missing vacuum term, an
incorrect neighbor count, an omitted energy-13 channel,
a lost fourth-order term, a formal-only approximation and a
claim outside the resolvent guard. A Sol paper check considered
the first-order block norms, double commutator and scalar
crossing. Neither the finite checks nor that focused review
certify the full proof.

Run from `ledger/evidence/YM-R428c/band` with OUT an existing
absolute directory and the preceding ground results as a
sibling. Use Python 3.10 or later with assertions enabled.

```sh
python3 -I -B band.py create "$OUT" > "$OUT/producer.txt"
python3 -I -B independent.py > "$OUT/independent.txt"
python3 -I -B coefficients.py >> "$OUT/independent.txt"
python3 -I -B band.py verify "$OUT" > "$OUT/verify.log"
HASHFILE="$PWD/results.sha256"
(cd "$OUT" && sha256sum -c "$HASHFILE")
```

## Not done / not checked

This uses the Hamiltonian at fixed spatial spacing. Passing
both bounds to a chosen infinite-volume reconstruction,
comparing with a finite Wilson time step, and removing a
spatial cutoff are different questions. The estimate does
not control weak bare coupling, where u grows. The source
review of K1 and this separate argument remains essential.
