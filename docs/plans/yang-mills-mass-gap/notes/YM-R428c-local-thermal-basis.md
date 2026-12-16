# YM-R428c K9b. A local tensor basis attaining the best thermal ranks

## Proposed result

Use the even periodic physical SU(2) systems of K9a
at `e16eea33`. Take \(N=3L^3\to\infty\) at fixed
spatial mesh. Either use the rotor with \(K-uM\),
\(\kappa=3/2\), or the symmetric Wilson step with
\(t\ge t_0>0\), \(\kappa=-\log(I_2(t)/I_1(t))\).
Use \(\xi=4u/3\) or \(8s/(1-e^{-4\kappa})\),
respectively. Take \(|\xi|\) in a sufficiently
small fixed disk, including zero. Write
\[
 E_i=\Delta_i/\kappa,\qquad q=p\kappa,\qquad
 \mathscr T(q)\text{ with eigenvalues }e^{-qE_i},
 \quad i\ge0,\quad E_0=0 .
\]
Thus \(\mathscr T(q)\) is the true normalized heat
operator at the selected time. Wilson p is a positive
integer. Use all physical flux sectors and all spins.

Assume that the first-band weight satisfies
\[
             B_p=\sum_{i=1}^N e^{-qE_i}\to\mu\in(0,\infty).    \tag{1}
\]
This includes K6's dispersed law and the fixed
magnetic product scaling of K8b. In particular
\(q=\Theta(\log N)\) by the two first-group bounds,
and \(Z_p=\operatorname{Tr}\mathscr T(q)\to e^\mu\)
by K7b. The construction uses p, the couplings and
the graph, without using \(\mu\), the true vacuum,
the true gap or the full spectral decomposition.

**Claim conditional on the inputs below.** There is a
finite tensor construction of ordered trial columns
with the following properties, as \(N\to\infty\).

1. A positive weighted sum of their rank-one operators,
   normalized by its own trace, approximates
   \(\mathscr T(q)/Z_p\) in trace norm with error \(o(1)\).
2. Choose at most R columns by the largest assigned
   weights. Uniformly in \(R\ge1\), the retained
   fraction differs by \(o(1)\) from that of the
   best rank-R subspace. This holds for projection
   of the heat operator and also for compression
   **before** taking the heat exponential or the pth
   power, using the true physical vacuum normalization.
3. For every \(R\ge2\) the excitation gap in the
   selected subspace, using its own top normalization,
   has error \(o(1/p)\) in the original energy units.
   The top-level error separately has this order.

The columns are vacuum approximations multiplied
by localized one-particle modes in distinct spatial
boxes. The linear combinations **within** boxes matter
at fixed nonzero interaction. Merely selecting
arbitrary individual square sites would not follow
from this argument. The construction attains the
rank laws in the absolute retained fraction. No
relative guarantee for a component of vanishing
weight follows.

## Labels and limitations

**Conjectured** pending source review. The inputs
are the analytic local columns of K9a, the minimum
of K8a at `482104f7` and the full pressure comparison
of K7b at `f98936dc`. The comparisons to K6, K8b
and K8c use their additional hypotheses. This note
extends the construction of K5b at `baddbd3b`.
The local link cutoff grows with N and the rank
counts a complete spatial slice. No efficient
contraction bound or fixed bond dimension follows.

## Evidence

### 1. Box construction

Write \(l=\log N\) in this note. For all sufficiently
large sizes take
\[
 n=\lceil l^2\rceil,\qquad h=\lceil l^3\rceil,\qquad
 b=\lceil l^6\rceil,\qquad d=\lfloor\log l\rfloor .
\]
Subdivide each periodic spatial coordinate into
successive full blocks of b vertices and one possible
remainder of length less than b. Cartesian products
of full blocks form the boxes. In the comparison
graph keep the internal edges of each box, with
all cross edges and remainder edges absent. Keep as
mode centers only faces whose vertices are at least
h from the box boundary. Denote these sets by
\(I_A\) for a box A. The number of omitted faces is
\[
        m=O(N(h/b+b/L))=O(N/l^3).                              \tag{2}
\]
There are \(O(l^{18})\) centers per box. This is an
asymptotic construction. The powers are chosen to
simplify the proof, not to optimize a finite run.

Use K9a (4) on each box separately. Let \(D_A\) denote
the real symmetric normalized energy matrix on **all**
its first-band face coordinates after Gram correction.
Let \(o_{A,P}\) be the ground-ratio columns, orthonormal
under that box's true ground law. Only their Taylor
coefficients are used for implementation. Compute
\[
       D_A^{(n)}=\sum_{r=0}^n \xi^r D_{A,r}
\]
and take a real orthonormal eigenbasis of the
principal matrix on \(I_A\). For each mode i record
its energy \(\varepsilon_i\), its box \(A_i\),
and its real unit coefficient vector \(c_{iP}\)
in that interior. Exact coefficients here and below
refer to the mathematical prescription. Eigenvalues
can be obtained by finite real symmetric matrix
operations. An arbitrary choice of eigenbasis at
a degeneracy is permitted. Use the interior mode
polynomial
\[
       f_i^{(n)}=\sum_{P\in I_{A_i}} c_{iP}
                      \sum_{r=0}^n \xi^r o_{A_i,P,r}.
\]
Embed these functions on the full spatial graph by
trivial extension. A mode column coefficient at
order r depends only on a neighborhood of radius
\(C(r+1)\) about its anchor by K9a. In particular
the collar h exceeds every required radius through
n for all large N.

Index trial columns by sets S of at most d modes,
with at most one mode in each box. Include the empty
set. Assign the numbers
\[
          e_S=\sum_{i\in S}\varepsilon_i,\qquad
          w_S=e^{-q e_S}.
\]
Use any fixed ordering of ties after sorting by
increasing \(e_S\). The implemented column is
\[
        \widetilde v_S=P_n\!\left(
                \psi^\circ\,\prod_{i\in S} f_i^{(n)}\right),     \tag{3}
\]
where \(P_n\) projects each physical link to
twice-spin at most n. Section 5 defines the finite
polynomial \(\psi^\circ\) for the common symmetric
vacuum factor. Its scalar normalization is immaterial.
The positive operator in the result is
\(\sum_S w_S|\widetilde v_S\rangle
\langle\widetilde v_S|\) divided by its trace.

### 2. Distribution of single-box energies

Write D for the exact full first-band matrix of
K9a. By the local support and stabilization of its
Taylor coefficients, the block direct sum of the
interior \(D_A^{(n)}\) differs from the principal
matrix of D on all kept faces by
\[
                      O(e^{-c n})                              \tag{4}
\]
in spectral norm. In fact the terms through n
agree entrywise. Between interiors of distinct
boxes the hopping coefficients through n vanish.
The tails are estimated in induced column norm
on a uniform smaller disk by K9a. The matrices
are real symmetric, so the same estimates apply
to the spectral norm. Uniform subgraph bounds
in K9a used only the free separation and the
positive drift budgets of K7, with constants
independent of box size.

Let \(E_{\min}=E_1\). For the true one-band
weights we have
\[
            e^{-qE_{\min}}\le C(1+q\xi^2)^{3/2}/N
                                    \le C l^{3/2}/N.            \tag{5}
\]
Indeed K8a's local minimum and bounded Hessian
give at least \(cN/(1+q\xi^2)^{3/2}\) grid
momenta with a lower-branch energy no more than
\(E_{\min}+C/q\). Use a small fixed constant
times \((1+q\xi^2)^{-1/2}\) for the momentum
radius. The grid resolves it since \(q=O(l)\)
and the exponentially small finite-size error
costs \(o(1)\) in the exponent. At zero coupling
use the exact flat band. Apply (1) to this partial
sum to get (5).

Interlacing after deleting m rows and columns
places each ordered interior eigenvalue between
\(E_i\) and \(E_{i+m}\), before the error (4).
Thus with \(w_i=e^{-q\varepsilon_i}\),
\[
 \sum_i w_i\to\mu,\qquad
 \max_A\sum_{i:\,A_i=A}w_i=o(1).                                \tag{6}
\]
In fact deleting the rows loses at most
\(m e^{-q E_{\min}}=o(1)\) in the full sum, and
(4) gives relative factor \(e^{O(qe^{-cn})}\).
The second bound follows from \(O(l^{18})\)
modes per box and (5). We also have
\[
             \min_i\varepsilon_i=E_{\min}+o(1/q).              \tag{7}
\]
For the upper use a ball of radius \(C/l\) about
momentum zero with C fixed sufficiently large.
There are more than m grid points by (2), each
with a lower branch within \(O(l^{-2})\) of the
minimum by K8a. Apply interlacing and (4).
The lower follows from the same comparison.

Writing \(s_A=\sum_{i:\,A_i=A}w_i\), the sum of
all product weights with no size cutoff is
\(\prod_A(1+s_A)\to e^\mu\) by (6). At size j
the sum is bounded by \((\sum_A s_A)^j/j!\),
so the tail beyond \(d\to\infty\) vanishes.
Consequently
\[
                  \sum_{|S|\le d} w_S\to e^\mu .               \tag{8}
\]
Only distinct-box sets are summed here and below.
The omission of repeated occupancies of one box
has been charged in (6)–(8). No physical independence
of excitations was used.

### 3. Product columns at the true vacuum

First take the symmetric unit vacuum \(\psi\) and
the exact full-graph columns \(o_P\) of K9a. Put
\[
    f_i=\sum_{P\in I_{A_i}} c_{iP}o_P,\qquad
    F_S=\prod_{i\in S} f_i,\qquad
    v_S=\psi F_S.
\]
Introduce the nonnegative test operator
\[
 \mathcal A=
 \begin{cases}
    (K-uM-E_0^{\rm raw})/\kappa &\text{rotor},\\
    (1-T/\lambda_0)/\kappa &\text{Wilson}.
 \end{cases}
\]
Here \(E_0^{\rm raw}\) is the unshifted rotor ground
energy and \(\lambda_0\) the true top eigenvalue of
the symmetric Wilson T. This letter \(\mathcal A\)
now denotes the test operator, with Fourier algebra
norms denoted by \([h]\) as in K9a. Consider the Gram
entries and the entries of this shifted form.

Freeze the coefficient vectors \(c_{iP}\) at the
selected real parameters when estimating analytic
remainders. They need not be analytic functions of
the coupling. For complex \(\xi\) continue the two
matrices by
\[
       \ell(F_S F_R),\qquad \ell(F_S A F_R),
        \qquad A=\psi^{-1}\mathcal A\psi .
\]
For the analytic expression use K9a's vacuum functional
and normalized ratio operator. On a common disk,
\[
 \|F_S\|_{[2]}\le (C l^9)^d=N^{o(1)},\qquad
 \|A f\|_{[0]}\le C\|f\|_{[2]}.                                \tag{9}
\]
The first estimate uses the square root of the box
mode count for the sum of absolute vector entries,
the uniform column bounds of K9a and the product norm.
For the second use the rotor drift or K6 (8) and
\(k_\beta/\kappa\le\sum_e \beta_e(\beta_e+2)/3\).
The latter follows from K3a (2) or the free Wilson
bound K8a (5). In particular the small Wilson
time step has been divided out before making the
estimate. The functional \(\ell\) has bounded norm
as the coefficient of the vacuum projection.
Thus the entries in these analytic matrices are
bounded by \(N^{o(1)}\) even with the growing d.

Replace the spatial graph by the disconnected boxes.
Every order through n of both matrices is unchanged.
For one choice of input faces, all the Taylor terms
of \(o_P\), A and the final vacuum projection fit
within distance \(C(n+1)\) of the selected faces.
For A acting on products, insertions can attach to
any active link but use at most n ancestral faces
in total. For the inverse square root of the Gram
matrix in \(o_P\), each nonconstant factor in the
binomial series costs positive order, so the same
support bound applies. Taking a union of neighborhoods
of many starting faces does not increase the required
collar thickness. Thus (9) and Cauchy's estimate on
a smaller disk bound the changes in individual entries
by \(e^{-c n}\) after decreasing c.

On the disconnected graph the normalized ground law
factors, and each mode column is the corresponding
combination of the orthonormal columns on its own
box. This follows from the component argument of
K9a §3. Within a box all chosen mode columns are
orthonormal and orthogonal to the vacuum even though
their coefficients came from a truncated matrix.
Therefore the product columns are orthonormal
between distinct choices S, including sets of
different sizes. The additive rotor operator gives
the sum of the single-mode Rayleigh energies on each
diagonal, differing from \(e_S\) by \(O(d e^{-cn})\).
For Wilson the normalized one-step map multiplies
on the components. A single-mode expectation is
\[
 \langle c_i,e^{-\kappa D_{A_i}}c_i\rangle
    \ \ge\ \exp[-\kappa\langle c_i,D_{A_i}c_i\rangle]
    \ \ge\ \exp[-\kappa(\varepsilon_i+C e^{-cn})].
\]
View \(c_i\) as zero outside its interior. This uses
scalar Jensen in its spectral measure. The same
choice of eigenmodes thus controls the Wilson step
without diagonalizing a compressed step after
discarding the box boundaries.

Returning to the full graph gives, uniformly in S
and R, after decreasing c,
\[
 \begin{split}
    |\langle v_S,v_R\rangle-\mathbf1_{S=R}|
                       &\le e^{-cn},\\
    \langle v_S,\mathcal A v_S\rangle
                       &\le b_\kappa(e_S)+ e^{-cn},
             \quad b_\kappa(x)=
       \begin{cases}x &\text{rotor},\\
               (1-e^{-\kappa x})/\kappa &\text{Wilson}.
       \end{cases}
 \end{split}                                                    \tag{10}
\]
All shifted form entries are bounded by \(N^{o(1)}\)
by (9). In particular the Wilson error in the
normalized transfer element is \(O(\kappa e^{-cn})\).
No large factor p on an unscaled error has entered.

### 4. Selection, trace norm and the gap

This section uses (10) and the same estimates after
finite replacement in §5. The total column count is
at most
\[
                    S_N=(N+1)^d=e^{o(n)} .
\]
Consequently the Gram matrix of the full family or
any subfamily differs from the identity by at most
\(S_N e^{-cn}\) in column norm. Its inverse square
root differs by the same order. Use this correction
to orthonormalize, writing \(x_S\) for the resulting
columns in the chosen subfamily. The shifted form
bounds (10) still hold with a smaller c, by the
entry bound following (10) and the column norms of
the correction. Each corrected column is within
\(e^{-c n}\) in Hilbert norm of its original vector.
These estimates hold **for any selection**. No
orthogonalization over unselected columns is needed.

In the rotor problem scalar Jensen gives
\[
 \langle x_S,\mathscr T(q)x_S\rangle
                   \ge w_S(1-o(1)),\qquad
 \langle x_S,\mathscr T(q/2)x_S\rangle
                   \ge \sqrt{w_S}(1-o(1)).                     \tag{11}
\]
One may also compress the generator to the selected
span first since the Rayleigh entries are unchanged.
For Wilson the expectation of the normalized step
is at least \(e^{-\kappa e_S}-\kappa e^{-cn}\).
Here \(e_S=O(d)\), \(\kappa\) is bounded, and
\[
        p\kappa e^{-cn} e^{\kappa e_S}
                   \le q e^{-cn+O(d)}=o(1).
\]
For all sufficiently large N the powers p and
\(p/2\) are at least one. Jensen for these powers
proves (11) with the same compression option on
the one-step operator. Only spectral powers are
used at \(p/2\). All the \(o(1)\) errors are
uniform in the chosen sets.

Take the full family of corrected columns and form
\[
                     C_N=\sum_S w_S |x_S\rangle\langle x_S|.
\]
By (1), K7b, (8) and (11),
\[
 \begin{split}
 \|\mathscr T(q)^{1/2}-C_N^{1/2}\|_{\rm HS}^2
 &=Z_p+\operatorname{Tr} C_N
       -2\sum_S\sqrt{w_S}\langle x_S,\mathscr T(q/2)x_S\rangle\\
 &\longrightarrow 0 .
 \end{split}
\]
The trace norm of the difference of the two squares
is bounded by this Hilbert–Schmidt norm times the
sum of the Hilbert–Schmidt norms of the roots.
This follows by factoring the difference in two
terms and uses no commutation. Replacing the
orthonormal columns by the original ones changes
the weighted sum by \(o(1)\) in trace norm, using
their norm differences and the bounded sum (8).
The common unknown scalar cancels on dividing
by the operator's own trace. This proves assertion 1.

For every R the optimal rank-R trace is bounded
above by the sum of the largest R assigned weights
of \(C_N\) plus the same trace norm error. Use
zero weights once the list is exhausted. On taking
just those columns and orthonormalizing within
the selection, (11) gives a lower bound by that
sum times \(1-o(1)\). The compressed-before-power
trace also has this lower bound, and its upper is
the exact spectral optimum by min–max. The estimates
are uniform in R and (8) is bounded, proving assertion 2.

For assertion 3 the vacuum is first in the order
and the second column has the least positive
single-mode energy, since all \(\varepsilon_i\)
are bounded below by a positive constant for
large N. The test operator \(\mathcal A\) is positive.
The vacuum diagonal in (10) is at most \(e^{-cn}\),
so in the two-column test the off-diagonal is at
most \(O(e^{-cn/2})\) by the form Cauchy inequality.
Min–max in any larger selected subspace thus
encloses the smallest shifted Ritz level between
zero and \(e^{-cn}\), and the second between
\(b_\kappa(E_{\min})\) and
\(b_\kappa(\min_i\varepsilon_i)+O(e^{-cn/2})\).
For Wilson the inverse of \(b_\kappa\) has derivative
uniformly bounded near these two levels because
\(\kappa\) and the energies are bounded. Use (7),
subtract the new ground energy and multiply by
\(\kappa\) to get \(o(\kappa/q)=o(1/p)\).
This separates the vacuum displacement from
the error of the excitation energy.

### 5. Finite columns and link projection

Use the centered logarithm g of the **symmetric**
vacuum. For Wilson it is the K3b pre-kick log plus
\(sM/2\). Write \(\psi=e^g/\sqrt{\mathcal Z}\) on
the real segment. Each nonconstant Fourier block
of each Taylor coefficient is assigned to its first
active link in some fixed ordering. With coefficients
through order n let the resulting sums be \(L_e\).
Each sum is supported on a graph neighborhood of
radius \(O(n)\) about e. Indeed the log term
comes from a connected set of its ancestral faces
and its active link belongs to their union. Set
\[
       p_n(x)=\sum_{j=0}^{n}x^j/j!,\qquad
       \psi^\circ=\mathcal Z^{-1/2}\prod_e p_n(L_e).
\]
Omit the unknown common scalar in all implementations.
For comparison only, use it on every column.

**Before the link projection.** The per-edge bounds
of K7 §1 give
\(\|L_e\|_{[2]}\le C|\xi|\). At order r the total
degree is at most \(4r\), so the polynomial norm
weight costs only \((1+4r)^2\). Use a smaller fixed
disk to absorb it. The tail of the log summed over
all assignments costs at most \(C N e^{-cn}\) in
\([2]\). Each \(e^{-L_e}p_n(L_e)-1\) costs at most
\(C e^{-cn}\) by the exponential series. Multiplying
the **relative** corrections including the omitted
log gives
\[
              \|\psi^\circ/\psi-1\|_{[2]}\le e^{-c' n}.
\]
The bound uses \(\exp(C N e^{-cn})-1\), which has
this size since \(n\ge l^2\). The comparison avoids
a bound on an extensive absolute exponential.

K9a's corresponding \([2]\) bounds on the first
columns, locality through n and (9) give
\[
   \|x_S^\circ/\psi-F_S\|_{[2]}\le e^{-c n},\qquad
   x_S^\circ=\psi^\circ\prod_{i\in S} f_i^{(n)} .
\]
Indeed multiplying the d mode factors costs at
most \(d(C l^9)^d=N^{o(1)}\) in the telescoping
error. At the true normalized vacuum, multiplication
by \(\psi\) maps the algebra norm bound to the Haar
Hilbert norm bound. Using (9) on the relative
difference also gives
\[
 \|x_S^\circ-v_S\|_2+
       \|\mathcal A(x_S^\circ-v_S)\|_2\le e^{-c n},\qquad
                  \|\mathcal A x_S^\circ\|_2\le N^{o(1)}.       \tag{12}
\]

**Tail of a marked link.** Each order-r log term
has link label at most r on any one edge. Each
order-r column term has label at most \(r+1\),
since it starts with at most one fundamental
label on that link and every ancestral face
can add at most one. Products with scalar
Gram entries and changes of face coordinates
do not increase this bound. Choose a fixed
\(z_0>1\) so that multiplying the small working
coupling radius by \(z_0\) still lies strictly
inside the convergent uniform disk. Weight the
Fourier norm by \(z_0^{\beta_e}\) on one link e.
This is submultiplicative by the fusion rule.
In this norm each \(f_i\) costs at most \(C l^9\)
by its coefficient bounds. The bound for
\(F_S\) is at most \(N^{o(1)}\).

Split the **exact** g into \(g_e\) consisting
of blocks active on e, and the remainder independent
of e. The weighted norm of \(g_e\) is bounded by
a constant by the per-link log estimate and the
extra \(z_0^r\). The weighted norm of
\(e^{g_e}F_S\) is thus at most \(C N^{o(1)}\).
Its one-link tail above n costs at most
\(C N^{o(1)}z_0^{-n}\) in supremum norm.
The multiplier \(e^{g-g_e}/\sqrt{\mathcal Z}\)
commutes with this projection and has Hilbert
norm at most \(e^{\|g_e\|_\infty}\), by comparison
with the unit vacuum. This bounds the one-link
Hilbert tail of \(v_S\). Sum the squared bounds
over the N commuting link projections and use
(12) to get
\[
                 \|(1-P_n)x_S^\circ\|_2\le e^{-c n}.            \tag{13}
\]
The polynomial product before this operation need
not have maximum link label n. Equation (13) is
the reason it is safe to impose that cap afterwards.

**Change in the forms.** Uniformly,
\[
                    \|[\mathcal A,P_n]\|\le C N .              \tag{14}
\]
For the rotor only the bounded magnetic potential
contributes. For Wilson use the contraction bound
if \(\kappa N>1\). Otherwise
\(\|e^{sM/2}-1\|\le C\kappa N\) since
\(|s|\le C\kappa\) and \(\|M\|_\infty\le N\).
Thus \(\|T-D_{\rm free}\|\le C\kappa N\), where
\(D_{\rm free}\) denotes the free step. Its top
eigenvalue is one and the perturbed top is bounded
away from zero, for example by the constant trial
and Jensen. Hence
\(\|T/\lambda_0-D_{\rm free}\|\le C\kappa N\).
The free step commutes with \(P_n\). Dividing by
\(\kappa\) gives (14).

With \(P=P_n\), the difference between the
unprojected form on x,y and the form on Px,Py is
\[
      \langle (1-P)x,\mathcal A y\rangle
           +\langle x,[P,\mathcal A](1-P)y\rangle .
\]
Apply (12)–(14) with \(x=x_S^\circ,y=x_R^\circ\).
The first argument is on the graph domain when
needed. The displayed expression costs \(e^{-c n}\)
after adjusting c. This controls form entries.
The commutator estimate alone would not imply a
bound on the graph norm of a discarded tail.
The Gram entries follow directly from (12)–(13).
This proves (10) for the finite columns (3) and
completes the three claims.

### 6. What must be computed

All coefficients in (3) can be formed from finite
products, electric labels and scalar functions.
For the rotor use the log recursion and the
resolvent expansion on the normalized group.
For Wilson one may compute at each required order
the raw step \(D_{\rm free} e^{sM}\), expand the
vacuum by its simple Riesz group and divide the
step by that eigenvalue and the vacuum multiplier.
This gives the same ratio coefficients as the K3b
periodic recursion at the chosen phase. Use real
parameters and the symmetric vacuum multiplier
for the final g. At any fixed order only finitely
many electric labels occur in a column or in an
intermediate product. Contour coefficients are
residues of scalar diagonal products, using
derivatives for repeated poles. Logarithms are
taken about positive free eigenvalues. The
expectation coefficients come from the vacuum
Riesz projection, and \(G^{-1/2}\) from the
binomial series at the identity. Locality permits
using compatible neighborhoods instead of the
full torus for these coefficients.

The final \(P_n\) has a finite central character
kernel per link. The weighted column sum is a
positive finite tensor expression with a common
vacuum factor on each side. For example, in the
sum over **all** columns a box can supply either
the empty term or one of its weighted modes.
A counter with values \(0,\ldots,d\) truncates
the total occupation. If only the leading R terms
are wanted, sort by \(e_S\) and restrict to the
desired list. No global Gram inversion is needed
to form the weighted sum. The proof uses an
orthonormalization to compare to the true
spectrum. Computation of a Ritz spectrum would
also require the form and overlap matrices.

One can further replace each spatial multiplier
in a Wilson form by
\(\prod_P p_n(s\chi_P/4)\). The relative
supremum error is \(O(\kappa N e^{-cn})\)
from \(|s|\le C\kappa\), bounded \(\kappa\)
and the exponential remainder. Relative left
and right multiplication of the exact symmetric
step thus changes the normalized test operator
by \(O(N e^{-cn})\). This fits within the preceding
estimates, including the eigenvalue comparison
for the compressed step. With that replacement
only intermediate electric labels through \(5n\)
per link are needed, since at most four faces
meet a link. This statement assumes exact scalar
coefficients or a separate rounding budget.

## Interpretation and open questions

The construction attains K8c's critical ranks at
`9ec19e30` under its additional assumptions and
the dispersed K6 law at `37670cf0` for the periods
allowed here. It includes cases with fixed nonzero
\(st\). The estimates are asymptotic and the chosen
collars and box sizes are large. The final number
of Peter–Weyl coefficients per link is
\((n+1)(n+2)(2n+3)/6\). The internal tensor indices,
intermediate states and setup costs may be much
larger. The construction gives neither a practical
32–96 dimensional guarantee at an accessible
lattice size nor a spatial continuum bound.

Sol separately checked the box counts, comparison
of forms in units of \(\kappa\), uniform rank and
gap estimates, and the need for the final link
projection. The full source awaits cross-family
review. No contraction at these asymptotic sizes
is reported.
