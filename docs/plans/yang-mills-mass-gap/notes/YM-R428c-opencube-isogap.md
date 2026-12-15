# YM-R428c L1b. An equal-coupling Wilson ratio bound on one open cube

## Results

Use the ordinary spatially open SU(2) cube with twelve
links, six faces and the full gauge-invariant Hilbert space.
The spatial and temporal Wilson couplings here **both**
equal \(\beta\). For the largest and second largest
transfer eigenvalues in decreasing order, define
\(\rho=\lambda_1/\lambda_0\). The energy gap is
\(-\log\rho\) in temporal lattice units.

The two exact reductions agree on 280 sets of matrix
statistics and all 280 spectral decisions. The table
intersects the intervals over the tested cuts at a given
beta. Displayed bounds are rounded outward. The cuts in
the last column achieve the best upper endpoint. Here
d is total degree, J is maximum twice-spin on an
external link and N is the number of retained states.
The internal graph still uses all 30,388 states through
degree 24.

| \(\beta\) | Lower \(\rho\) | Upper \(\rho\) | d, J, N |
|---:|---:|---:|---|
| 0.5 | 0.0002273581 | 0.0002291842 | 12, 3, 368 |
| 1 | 0.0029634217 | 0.0033539085 | 12, 3, 368 |
| 1.5 | 0.0095550519 | 0.0178421484 | 14, 3, 848 |
| 2 | 0 | 0.1219776286 | 16, 3, 1880 |
| 2.25 | 0 | 0.5768935694 | 14, 3, 848 |
| 2.3898, 2.5, 2.75, 3, 4 | 0 | 1 | all inconclusive |

This is a discrete grid. A zero lower endpoint for the
ratio leaves the upper end of the gap open. In particular
the main target at 2.3898 is **unresolved by this test**.
At \(d=20,J=4\) there, on the common shifted scale,
the finite vacuum lower value is \(4.52098\cdot10^{-5}\).
The exterior D allowance is below \(5.50\cdot10^{-9}\).
The much larger allowance for paths leaving the graph
and returning is \(4.083\cdot10^{-5}\) rounded up.
The upper ratio 0.074671 one would obtain by ignoring
these paths is **invalid**. Increasing the external rank
alone leaves the dominant cost untreated.

The grouped calculation changes the decisions, including
at 2.25. At its best cut the ungrouped upper ratio clips
at one. The counts below count parameter and cutoff
combinations, not independent physical systems.

| Strict upper gate | Pass | Miss | Extra passes from grouping | Extra passes if path charge deleted |
|---|---:|---:|---:|---:|
| 1 | 126 | 154 | 18 | 58 |
| 1/2 | 108 | 172 | 6 | 62 |
| 1/4 | 104 | 176 | 20 | 56 |

**Status.** Reproduced arithmetic, conditional physical
comparison. The proof uses K5c1 and L1a with no assumed
fit of a low spectrum. A separate Sol paper check accepted
the excursion identity and the spectral comparison with
a positive vacuum lower bound. The thresholds and the
two reductions were frozen at `317406e4` and `9c354a1c`.
This does not address uniformity in spatial volume or
the continuum mass gap. At finite volume strict positivity
of a Wilson kernel is itself enough for simplicity of
the leading eigenvalue. The point here is quantitative
control of its separation and of the truncations.

## Why the intervals include every spin

Use the notation in the [registered arithmetic](../ledger/evidence/YM-R428c/isogap/design.md)
and [L1a](YM-R428c-opencube-isostep.md). The rotor and the
periodic side-two problem use different transfer operators.
Here the temporal convolution after gauge projection has
diagonal D on the trivalent open cube. The spatial weight
is \(V=e^{\tau(A-I)}\), where \(\tau=6\beta\) and
\(A=S/12\) on the complete space. It is a positive
contraction. The common shift contributes no log-ratio.
The transfer is compact, since the single-link multipliers
decay factorially and the number of edges is fixed.

### 1. Cutting D

Write K for the diagonal projector implementing the two
external cuts. The positive operators \(\sqrt D V\sqrt D\)
and \(\sqrt V D\sqrt V\) have identical nonzero
eigenvalues with multiplicity by the two orders of a
product and its adjoint. In the second ordering the
omitted term \(\sqrt V(1-K)D\sqrt V\) is positive,
with norm at most the largest omitted \(D_i\).
Switching back on the retained block and applying min-max
gives
\[
 \lambda_j(K\sqrt D V\sqrt D K)\le\lambda_j(T)
 \le\lambda_j(K\sqrt D V\sqrt D K)+Y/H^2.                       \tag{3}
\]
The proof uses the positive operator ordering in the
second representation. Directly discarding off-block
entries in the first representation would not give it.

For completeness, the ratios \(I_{j+1}/I_j\) decrease
in integer j. In \(I_m I_n\) the coefficient of
\((\beta/2)^{m+n+2r}\) is
\[
                \frac{\binom{m+n+2r}{m+r}}{r!(m+n+r)!}
\]
by Vandermonde's identity. The central binomial
coefficient strictly exceeds its neighbor in the
comparison \(I_j^2>I_{j-1}I_{j+1}\) for \(j\ge1\).
This is the usual [Turán inequality for modified Bessel
functions](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/4B0B426A0395CFF83D07657E126CA997/S000497271000002Xa.pdf/turan_type_inequalities_for_modified_bessel_functions.pdf#page=2).
The first multiplier \(I_2/I_1<1\) is the mean normalized
fundamental trace under the one-link density. At fixed
total label the product is increased by balancing any
two labels differing by at least two. It decreases on
adding labels. Thus above degree 24, even parity and
balancing give the degree-26 virtual word in the design
as an upper bound. The remaining omitted labels are
enumerated. Positive Bessel series through 64 have
subsequent ratio at most \(4/66^2\) starting after term
65. The link and word enclosures in the design follow
by rational operations and integer square-root tests.

### 2. Departures from the graph and returns

Set \(P=1_{\{n\le24\}}\), \(A_R=PAP\) acting on P,
\(B=K\sqrt D\), \(E=1_{\{22,24\}}(n)\), and
\(C_*= (1-P)AP\). Only the two boundary shells
can depart in one hop, so \(C_*=C_*E\) and
\(\|C_*\|\le1\). For \(n\ge2\) the power identity is
\[
   PA^nP-A_R^n=
     \sum_{k+l+j=n-2} A_R^k C_*^* A^j C_* A_R^l .
\]
It follows by inserting P and \(1-P\) between steps,
grouping paths by their first exit and last return.
The middle power is the **full** one and permits
arbitrarily many further visits. No positivity of
the difference is used.

Put \(a_k=\|E A_R^k B\|\). We have \(a_0=0\)
and \(a_k\le1\). For \(1\le k\le80\), L1a (2) bounds
the rounded term. The column error in L1a costs at
most \(200k\sqrt{B_2}/(QH)\) by the Hilbert–Schmidt
norm, and replacing B costs at most \(2/H\) on
the true contraction. Hence \(a_k\le m_k/H\).
Multiplying the identity by the Poisson coefficients
of the shifted exponential and summing j first gives
an upper bound on the operator error
\[
   \|B(V-e^{\tau(A_R-I)})B\|
      \le\sum_{k,l\ge0} a_k a_l\,\Pr(X\ge k+l+2),
          \qquad X\sim{\rm Poisson}(\tau).
\]
If either k or l exceeds 80, the power is at least 83.
Count at most \({n\choose2}\) terms at power n and use
the factorial moment to bound that tail by
\(\tau^2\Pr(X\ge81)/2\). The upper normalization U
in the design lowers the cumulative probability and
therefore raises the survival bound. This gives precisely
\(E_{\rm path}/H\) including all orders.

### 3. Finite arithmetic and a spectral enclosure

With \(B_*=K\operatorname{diag}(b_i/H)\), the
change from B to \(B_*\) on both sides of the
contractive finite exponential costs at most \(4/H\).
L1a (1) contributes at most
\(25000\sqrt{B_2}/(QH)\) by the column bound. The
exact matrix is symmetric, so symmetrizing the approximate
M does not enlarge this operator error. Its total is at
most \(E_{\rm num}/H\). In this paragraph M uses
the raw reconstruction and \(M_s=(M+M^*)/2\).

The vacuum trial vectors in the design are constant on
each orbit. Their iteration is \(C M^*\), where
\(C=QH^2\) is scalar, so no powers need be stored on
the complete dense matrix. Every Rayleigh quotient on
the real M is one for \(M_s\), without a convergence
assumption. Thus \(L_0/H\) lower-bounds its first
eigenvalue. Its compression to the constant and the six
faces splits into
\[
 C^{-1}\begin{pmatrix}
 a & \sqrt6(p+q)/2\\
 \sqrt6(p+q)/2& f+o+4r
 \end{pmatrix},\qquad
 \frac{f+o-2r}{C}\ (2),\qquad
 \frac{f-o}{C}\ (3).
\]
The labels in this display are the six integer entries
of the registration. The larger scalar root is at least
\(a/C\), and the ordering checks put it above the lower
bounds on both other types. Interlacing gives simultaneous
ordered lower bounds on the first six excited eigenvalues.
A negative lower bound contributes zero to a lower bound
on their squared magnitudes. Such clipping is not by
itself a lower bound of zero on a negative eigenvalue
of \(M_s\).

Finally \(\|M_s\|_{\rm HS}^2\le\|M\|_{\rm HS}^2=P/C^2\),
where P now denotes the integer statistic in the design.
Subtract the occupied squared lower bounds other than
the level being bounded. This gives both upper bounds
\(U_0,U_1\) there, even if other levels of the
approximate matrix have negative sign. Ordered
self-adjoint perturbation costs at most the operator
norm on either side, and (3) adds its cost only above.
The true eigenvalues are nonnegative, so the final zero
clipping is valid. All ratio decisions use outward
rounding before testing a strict gate.

## Reproduction

SRC is the absolute `ledger/evidence/YM-R428c/isogap`
directory, GRAPH the K5c1 `desktop.bin` and RAW the
directory of L1a outputs. Register hardware before replay.
Both readers start from their corresponding copies of the
same measured columns. The first reads per column and
group. The second uses a memory-mapped transpose
accumulation and link-label multiplicities, with factorial
recurrences in the Bessel input. Kimi K3.1 Pro via Pi
wrote the second statistics and interval programs from
the two abstract specifications. The command-line input
of the latter was changed to read the named data file
before freezing. The raw reduction ran on the desktop
and the ARM64 Mac, with the two decision readers on a
single low-priority desktop core. There are no open
machine claims.

```sh
python3 -I -B "$SRC/primary.py" "$GRAPH" "$RAW/desktop.bin" >statistics.txt
python3 -I -B "$SRC/other.py" "$GRAPH" "$RAW/orbits.txt" "$RAW/mac.bin" >other-statistics.txt
python3 -I -B "$SRC/bounds.py" stats >gate.log
python3 -I -B "$SRC/bounds.py" bounds >bounds.txt
python3 -I -B "$SRC/other_bounds.py" other-statistics.txt >other-bounds.txt
python3 -I -B "$SRC/bounds.py" report >report.log
sha256sum -c "$SRC/results.sha256"
```

The signed decision rows are in
[the table](../ledger/evidence/YM-R428c/isogap/bounds.txt).
The final two columns report the deliberately incomplete
and the ungrouped controls respectively.
