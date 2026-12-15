# YM-R428c K4f. A growing Wilson cube with a sublogarithmic electric cutoff

## Result

Use the physical SU(2) transfer \(A=\sqrt D e^{sM}\sqrt D\)
of K4e at `b79ef5c5`. Let the spatial side L grow,
\(N=3L^3\), and assume for fixed constants
\(\rho,c>0,\ U<\infty\) that
\[
       t\ge N^\rho,\qquad |s|t\le U,\qquad
                 c\le p/t\le N^{o(1)},                         \tag{1}
\]
where p is an integer. The temporal and spatial Wilson
couplings are t and s, respectively. Here the upper bound
on \(p/t\) means it is eventually smaller than every
positive power of N. Keep the spatial lattice mesh fixed.

**Proposed theorem.** Let \(P_J\) keep all links through
twice-spin
\[
        J=\left\lceil (1/4+\delta)
                          \frac{\log N}{\log\log N}\right\rceil
                       \quad (\delta>0\ \text{fixed}).
                                                               \tag{2}
\]
At both \(l=p,2p\) we have
\[
   0\le 1-\frac{\operatorname{Tr}(P_J A P_J)^l}
                     {\operatorname{Tr} A^l}\longrightarrow0 .  \tag{3}
\]
The traces are over every physical flux sector. For each
fixed \(E\ge0\), take every ordered level with
\(\lambda_i\ge e^{-E/t}\lambda_0\). Let \(\mu_i\) be the
corresponding ordered value after compression. Then
\[
     \sup_i p\log(\lambda_i/\mu_i)\longrightarrow0              \tag{4}
\]
over this window, also for sector lists using the same
full-vacuum threshold. Thus both p and t times the
absolute errors in log eigenvalue ratios tend to zero.
For \(0\le st\le1/4\) this covers the full first gap by
K4e (7). The relative comparison of the full traces in
(3) does not require prior knowledge of that gap.

A spatial magnetic polynomial of any fixed degree
\(d>1/\rho\) **per face** can be used with (2) by
the construction of §5, changing these vanishing errors
by \(o(1)\). In particular, at the aspect
\[
 L=2p,\qquad t=\frac{2p}{\log p+b},\qquad |st|\le U
                                                               \tag{5}
\]
with fixed real b the magnetic degree four suffices.
The total link dimension before gauge projection is
\(\sum_{i=0}^J(i+1)^2=O((\log N/\log\log N)^3)\).
No matching lower bound on the necessary cutoff,
nor on the contraction cost, is asserted. Along (5)
this comparison allows fixed **nonzero** \(st\) without
giving the limiting value of the traces there.

## Labels

**Conjectured** for the analytical argument.
**Inconclusive** for continuum Yang–Mills, an isotropic
weak-coupling sequence and practical contraction cost.

## Evidence

### 1. A moment of the spin on one link

Let \(Q_{e,i}\) project on twice-spins at least i on
one link. Consider either W, any physical unit vector
supported in the original window in (4), or T, the
physical density \(A^l/\operatorname{Tr}A^l\). Write
\(q_j\) for that state's probability of exact label j
on this link. Extend the state by zero to the product
Hilbert space. Its reduced density on the link is
invariant under independent left and right translations,
by gauge invariance at the endpoints. For unitary
left translation by
\(g_z=\operatorname{diag}(e^z,e^{-z})\), initially at
imaginary z, the trace against the state is therefore
the average of \(\chi_j(g_z)/(j+1)\). Use complex
translation as in the
[McBryan–Spencer method](https://haltasaki.github.io/OL/ATSP/pdf/ATSP_2DXY_4.pdf);
here time is discrete and the twist is on a temporal
Wilson bond.

Fix \(a>0\), an integer \(m\ge1\) and a profile
\(h_0=a,\ldots,h_m=0\). In T take \(2m+1\le l\).
Set
\[
 {\cal C}= 2t\sum_{j=0}^{m-1}
               (\cosh(h_j-h_{j+1})-1)
             +8|s|\sum_{j=0}^{m-1}(\cosh h_j-1).
\]
Then
\[
 \sum_j q_j\frac{\sinh(2a(j+1))}{(j+1)\sinh(2a)}
 \le
 \begin{cases}
  \exp({\cal C}+(2m+1)E/t) &\text{in W},\\
  \exp({\cal C}) &\text{in T}.
 \end{cases}                                                    \tag{6}
\]

**Whole steps and the twist.** Write
\(S=e^{sM/2}\sqrt D,\ A=S^*S,\ T_0=SS^*\), and let
\(L_z\) denote the left translation on the marked link.
On the full product, for imaginary z,
\[
 S A^m L_z A^m S^*
       = T_0^m e^{sM/2}D L_z e^{sM/2} T_0^m .                   \tag{7}
\]
The twist commutes with each electric half, so only
whole strictly positive Wilson kernels occur in the
integral for the right side. At zero twist this is
\(T_0^{2m+1}\). For the W vector x write
\(S=V\sqrt A\) by polar decomposition. V is unitary
since S and its adjoint have zero kernel and dense
range. Choose \(y=V A^{-m-1/2}x\), well defined on
the window. The matrix element of (7) at y is then
exactly \(\langle x,L_z x\rangle\). The relevant
untwisted bound with absolute boundary values is
\[
  \langle |y|,T_0^{2m+1}|y|\rangle
      \le\lambda_0^{2m+1}\|y\|^2
      \le \exp((2m+1)E/t).
\]
The full product top equals the physical one by
positivity. In T take the trace with one gauge
projection and the \(l-(2m+1)\) additional whole
steps, cycling S through the gauge projection.
Equivalently start at the twist in
\(\operatorname{Tr}_{\rm full}(\mathcal G A^l L_z)\)
with \(\mathcal G\) the Haar gauge projection. The
other steps commute with that projection. The
untwisted integral equals the physical trace.
No translation need commute with \(\mathcal G\).

**Contour shift.** The whole-step matrix elements are
holomorphic in \(e^z\in\mathbb C^\times\), using half
the matrix trace on complexified products in place
of a real-part operation. For fixed real shifts of
the integration variables, multiplication on the left
by \(g_h\) preserves the integral of a holomorphic
integrand. This follows by Haar invariance for purely
imaginary h and the identity theorem. Only interior
variables are shifted. All holomorphic kernels are
bounded on the compact integration domain and compact
parameter sets. In particular no continuation of
the open boundary vectors is used.

At \(z=2a\) shift the two faces of the marked
temporal bond by opposite angles of size a, choosing
signs to cancel the twist there. Use the successive
shifts \(\pm h_j\) on the two sides until reaching
the unshifted endpoints. A bond with endpoint
shifts v and w has complexified scalar trace with
real part
\[
       \operatorname{Re}\tfrac12\operatorname{Tr}
            (g_v U V^{-1}g_w^{-1})
         =\cosh(v-w)\, X(UV^{-1}).
\]
At a spatial face the one shifted link contributes
a factor \(\cosh h_j\) to the real part, also for
an inverse link. There are four such faces. Put the
time gauge seam outside the displaced interval or
next to an unshifted endpoint, so no seam separates
two shifted variables. If the two endpoints are
identified up to gauge they remain unshifted. These
observations give the cost \({\cal C}\) by the triangle
inequality relative to the ordinary positive path
integral. Normalizing constants have not changed.

Finally the Laurent coefficients on the unit circle
are nonnegative sums of the weights \(q_j/(j+1)\),
with one term per weight in the representation.
The holomorphic integral has a convergent Laurent
series on the punctured plane. Nonnegative summation
at \(e^{2a}\) thus gives exactly the character average
in (6) without presuming an exponential spin moment.
This proves (6) in both settings.

### 2. Choosing the time profile

Take \(m=\lfloor ct/4\rfloor\), so that for large N
the requirements of (6) hold even for \(l=p\).
Write \(b_0=m/t\) and \(u=t|s|\). Choose
\(a=2\log J\). Sample the reverse of the rising profile
of K4d on the mesh \(1/t\). More explicitly, on
\([0,b_0]\) let r start at zero, wait there as needed,
and then rise to a according to
\[
          r'=a/b_0+4\sqrt u\,\sinh(r/2).
\]
It reaches a within time \(b_0\), and set
\(h_j=r(b_0-j/t)\). As in K4d,
\[
 \int_0^{b_0}\big[(r')^2+8u(\cosh r-1)\big]\,dv
   \le a^2/b_0+16\sqrt u\,(\cosh(a/2)-1).                      \tag{8}
\]
Indeed write \(w=4\sqrt u\sinh(r/2)\), change variable
from time to r on the moving part and use
\((r')+w^2/(r')\le a/b_0+2w\).

By (1) the maximum increment is
\(O((a+J)/t)=o(1)\). Cauchy–Schwarz on each time
interval gives
\[
   2t\sum_j(\cosh(h_j-h_{j+1})-1)
                  \le(1+o(1))\int_0^{b_0}(r')^2\,dv .
\]
The upper Riemann sum for the increasing magnetic
cost exceeds its integral by at most
\(8u(\cosh a-1)/t=O(J^2/t)\). Therefore
\({\cal C}=O(J+\log^2J)\), uniformly for (1).
The window penalty in (6) stays bounded.

For any fixed nonnegative integer d and first label
\(i\ge J-d\), the normalized character at real
argument is increasing in the label and at \(J-d\)
it is at least \(e^{2a(J-d)}/(J-d+1)\) by its
largest weight. It follows that for suitable
constants, in both W and T,
\[
        \sum_{j\ge J-d} q_j\le U_J,\qquad
 U_J=\exp(-4J\log J+O_d(J))=N^{-1-4\delta+o(1)} .               \tag{9}
\]
Choose one positive upper envelope of the indicated
form for the comparisons, including both periods.
The estimate applies to every superposition in W,
not just to a list of eigenvectors. In particular
the union bound gives
\(\|(1-P_J)F\|^2\le N U_J\) on the spectral window F.

### 3. Cross terms at the cutoff

Charging the discarded probability independently
at every time slice would introduce a large factor p.
We use the tangents of K4e with the jump size of
each off-diagonal term kept explicit.

For the chosen edge e consider two disjoint label
sets R and Q at distance at least k in twice-spin,
where k is a fixed positive integer. Use the same
symbols for the projections. For \(l=p,2p\),
\[
  \frac{\|R A Q\|}{\lambda_0}
      +\frac{\|R A Q\|_l}{(\operatorname{Tr} A^l)^{1/l}}
                       \le C_k |s|^k .                         \tag{10}
\]
For the second norm the subscript denotes Schatten
order. Use the single-link factorization in K4e §2,
\(A=V_0^* e^{sM_e} V_0\) with
\(V_0=e^{s(M-M_e)/2}\sqrt D\). The factors \(V_0\)
preserve the marked label, and one application of
\(M_e\) changes it by exactly one when nonzero.
Thus only Taylor orders k or higher in the middle
factor can contribute. Their operator norm is bounded
by \(e^{4|s|}(4|s|)^k/k!\). By the resting comparison
\[
 \|V_0\|^2\le\lambda_0,\qquad
 \|V_0\|_{2l}^{2l}\le(\operatorname{Tr} A^l)
                             \sum_{i\ge0} d_i^2 a_i^l .
\]
This includes the full discarded block. The series
is bounded uniformly since \(a_i\le a_1^i\) and
\(a_1^l\le\exp(-l\operatorname{arsinh}(3/(2t)))\)
stays below a fixed number less than one by (1).
Hölder proves (10). In particular no dimension has
been assigned to the infinite part of the spectrum.

Choose a fixed integer \(d>1/\rho\). In a crossing
from labels at most J to labels above J use a near
part \(J-d+1,\ldots,J\) and a far part \(0,\ldots,J-d\)
on the retained side. The near part uses (10) with
\(k=1\) and both sides have (9). The far part uses
\(k=d+1\), without needing any small probability.
In W split \(1-P_J\) into the disjoint first-offending
terms of K4e. The absolute cross term for any unit
x in the window obeys
\[
   |\langle P_J x,A(1-P_J)x\rangle|/\lambda_0
              \le C_d N(|s|U_J+|s|^{d+1}).                    \tag{11}
\]

For T use the following interpolation, for a projection
R on a specified set of labels, \(0\le v\le l/2\).
Write \(Z_l=\operatorname{Tr}A^l\). Then
\[
         \|R A^v\|_{l/v}/ Z_l^{v/l}
            \le\left(\operatorname{Tr}(R A^l)/Z_l\right)^{v/l}.
                                                               \tag{12}
\]
For \(0<v\le l/2\) take the nonzero singular values
via \(R A^{2v} R\) on R and use the scalar power
\(l/(2v)\ge1\) in the compression trace inequality.
Indeed Jensen on its eigenvectors gives
\(\operatorname{Tr}(R A^{2v}R)^{l/(2v)}
\le\operatorname{Tr}(R A^l)\). The zero endpoint
uses the operator norm. Apply (12) to the two
sides of the cross trace with powers \(l/2\)
and \(l/2-1\), and apply (10) to the middle.
The surrounding commuting label restrictions do
not increase either outer norm. As in K4e this
yields
\[
 \frac{|\operatorname{Tr}(A^{l-1}P_J A(1-P_J))|}{Z_l}
       \le C_d N(|s|U_J^{1-1/l}+|s|^{d+1}).                   \tag{13}
\]
Only the total l must be an integer for the path
argument. The split powers in (12) can be fractional.

### 4. Assembling the trace and window limits

By the projected-vector tangent of K4e (6), the full
relative trace loss is at most
\[
     N U_J+C_d N l\big(|s| U_J^{1-1/l}+|s|^{d+1}\big).
\]
Here \(U_J^{-1/l}=1+o(1)\) for the chosen envelope,
\(l|s|\le N^{o(1)}\) up to fixed factors, and
\(Nl|s|^{d+1}\le C_d N^{1-d\rho+o(1)}\to0\).
Equation (9) proves (3).

Use K4e (5) with \(r=e^{-E/t},\ v=N U_J\)
and c there replaced by the right side of (11).
Then \(p(1-r)\le E p/t\), \(v=o(1)\) and the
product of p with the cross bound tends to zero.
Since \(r\to1\), \(p(1-\mu_i/\lambda_i)\to0\)
uniformly. The same holds for \(p\log(\lambda_i/\mu_i)\),
proving (4). The argument applies in every sector
because P preserves it. No lower on the relative
thermal mass of a rare flux sector is needed for
this window statement.

### 5. A finite local polynomial

Replace \(e^{sX}\) on each spatial face by
\(\sum_{r=0}^d(sX)^r/r!\). Its pointwise relative
error is bounded by \(e^{2|s|}|s|^{d+1}/(d+1)!\).
Thus the product is positive for all sufficiently
large sizes and has relative error
\(\epsilon=O_d(N|s|^{d+1})\) with \(p\epsilon=o(1)\).
The transfer sandwiched by the two electric halves
and compressed by \(P_J\) lies between \(1\pm\epsilon\)
times the original compression in form order.
Min–max therefore changes the two trace ratios by
factors \(1+o(1)\) and adds \(o(1)\) to the scaled
log errors in (4). The one-sided sign in (3) and
(4) concerns the exact compression only.

This leaves only the labels through J in D and a
finite polynomial on every spatial face. Haar
integration, vertex gauge projection and full
center-sector labeling all have finite tensor
descriptions. At (5) choose any \(\rho\) strictly
between \(1/4\) and \(1/3\). Degree four suffices.
In the more restrictive regime of K5 with
\((st)^2\log p\to0\), (3) also preserves its limiting
two-period cost \(48e^{-3b}\). Away from that small
interaction regime, (3) transfers a trace calculation
to finite labels but does not supply the missing
trace value.

## Not done / not checked

The single-link moment, sampled trajectory, cutoff
split and asymptotic powers were checked on paper by
Sol. The proof uses the resting-link comparison and
two projection inequalities of K4e. A full independent
source audit remains open. No lattice run is claimed
in this note. The constant \(1/4\) is sufficient in
an upper construction with a strict margin. Sharpness
is open. The time scale in (1) is anisotropic. The
limit does not imply a mass gap for isotropic continuum
Yang–Mills.
