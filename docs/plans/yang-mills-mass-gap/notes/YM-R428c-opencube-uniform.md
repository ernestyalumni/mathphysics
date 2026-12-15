# YM-R428c K5c7b. One trial space for an entire coupling and time interval

## Result

On the **single open spatial SU(2) cube** of
[K5c1](YM-R428c-opencube-tensor.md) use \(H=K-cS/2\), where
\(2K=\sum_e i_e(i_e+2)\), \(i_e\) is twice-spin and S sums
the six fundamental traces. The spatial mesh is fixed and
the time evolution is continuous. In particular **c is not
the isotropic Wilson coupling**.

The five training points \(0,1/2,1,3/2,7/4\) of
[K5c6b](YM-R428c-opencube-continuation.md) suffice for the
following uniform estimates, including extrapolation to two.
Keep total degree through 20 and link labels through four
(55 single-link matrix coefficients). Use the same
35-dimensional physical span for the entire interval and
diagonalize the small matrices at each c. Retain two scalar
states, one doublet and one triplet. For every
\(0\le c\le2\) and **every real** \(2\le p\le256\),
the resulting rank-seven model satisfies
\[
 \boxed{W_0\ge0.99997376,\quad W\ge0.99994,\quad
        W_X\ge0.99301632,\quad
        p|\Delta'-\Delta|\le0.00698368 .}                     \tag{1}
\]
The fractions refer to the vacuum, full heat trace and six
lowest excited heat weights. Use a common energy reference
in numerator and denominator. \(\Delta\) is the true first
gap and a prime denotes the trial. Moreover
\[
    \frac{\sum_{j=1}^6 e^{-p E'_j}}
         {\sum_{j\ge1} e^{-p E_j}}>0.99
         \quad(5\le p\le256),                                 \tag{2}
\]
where the vacuum has index zero. This last denominator
includes **every excitation and every spin**. Equation (2)
strengthens the registered target starting at 16.

The input cap five (91 local coefficients) also gives (1)–(2).
For cap three (30) the registered scalar tests pass on
\([0,13/16]\). The next cell fails the A tolerance, with no
later complete pass. This is a limitation of the certificate.
These are local representation dimensions on the open graph,
distinct from a global spatial rank or the bond dimension of
an infinite tensor network.

**Status.** The polynomial comparisons are reproduced by two
exact reducers. The spectral and trace implications are proof
candidates conditional on K5c1–3, including the ordering and
lower forms. No spatial tiling, continuum limit, volume scaling
or large-\(\beta\) extrapolation follows.

## 1. Why one witness controls two spectra

Use the [K5c2 lower forms](YM-R428c-opencube-gap.md) and the
[Schur decomposition of K5c3](YM-R428c-opencube-levels.md).
Let P be the seven-dimensional free seed, \(Q=1-P\),
\(B=QHQ,\ x=QSw/2\) on Q, and \(N=\|w\|^2\) for the free
representative w in A, E or T. Let \(\delta=1\) only in A,
including its ground branch G. With \(\gamma=411/64\),
\[
 B\ge D_*=\gamma I+\mathbf1_{\{n>20\}}(K-33)
\]
uniformly, using the two signed endpoints and affine
interpolation. Here n is the sum of twice-spins.

The small space includes P exactly. In A the complementary
trial vectors are the eight G and A probes, two at each
positive training point, after subtracting their P components.
The E and T blocks each use four probes and their symmetry
copies. Projection on a spin cap commutes with these
symmetries. The cyclic subtraction in E is essential to
remove rounding leakage. This is the same Y space as in K5c6b
because the free columns can be subtracted and nonzero
scales undone. In each block the prefix tests of
[K5c7a](YM-R428c-opencube-residuals.md) give independence.
The dimension is \(7+8+2\cdot4+3\cdot4=35\).

For \(z<\gamma,\ z\ne0\) define
\[
 \begin{aligned}
 f(z)&=6-z+\delta\,3c^2/(2z)
               -c^2\langle x,(B-z)^{-1}x\rangle/N,\\
 F&=6-z+\delta\,3c^2/(2z)
                +(\langle q,(B-z)q\rangle-2c\langle x,q\rangle)/N,\\
 r&=cx-(B-z)q,\qquad
 \epsilon=\langle r,(D_*-z)^{-1}r\rangle/N .
 \end{aligned}
\]
The full Schur function f is the minimum of F over the Q
form domain. The trial Schur function \(f_Y\) is its minimum
in the corresponding complementary trial span. Completing
the square at any q in that span gives
\[
                 F-\epsilon\le f\le f_Y\le F .                \tag{3}
\]
There is no need to invert a matrix with rounded entries
in this comparison. In particular no part of r may be
projected away after applying S.

For positive z the derivative of either minimized function
is at most \(-1\). Both are positive at 3. Indeed
\(\|x\|^2/N\) is \(11/4\) in A and \(5/4\) otherwise,
so it suffices to check
\[
  3+c^2(1/2-(11/4)/(\gamma-3))>0,\qquad
  3-c^2(5/4)/(\gamma-3)>0 .
\]
The true roots are at most six by K5c3. On a passing cell
the witness has \(1\le z\le49/8\) and \(|F|+\epsilon\le
39\cdot10^{-6}\). Thus the trial function is negative at
\(6.13<\gamma\), by decreasing from the witness. Each
function has one root in \((3,6.13)\). These are the
positive roots to keep, with multiplicities 1, 2, 3. The
next Ritz energy is at least \(\gamma\) by restriction to Q.
By (3) and monotonicity the two roots lie in
\[
   [z+\min(0,F-\epsilon),\ z+\max(0,F)].
\]
The trial excess belongs to \([0,|F|+\epsilon]\).

For G and \(c>0\) write \(z=-c^2 b\), so the scalar part
is \(6+c^2b-3/(2b)\). It is negative at \(1/5\), even
before subtracting the resolvent. At \(3/10\) a lower
bound for both functions is
\(1+c^2(3/10-(11/4)/\gamma)>0\).
Their b derivatives are at least \(c^2+50/3\) on the
bracket. Reversing the order in b for the energies
therefore gives
\[
   0\le E'_0-E_0\le\frac{c^2}{c^2+50/3}(|F|+\epsilon)
                       \le\frac{12}{62}(|F|+\epsilon).
\]
At zero take the continuous chart \(b=1/4\). The exact
energies are then 0 and six copies of 6 in both spaces.
Neither the proof nor the bounds on ordered energies
require a hypothesis on crossings among A, E and T.

## 2. Arithmetic over a closed interval

Use the [registration](../ledger/evidence/YM-R428c/uniform/design.md)
at `1f9c4ed4` and the three files at `dee269c5`.
The data are all 6,561 [complete products](YM-R428c-opencube-residuals.md)
from `711b81a4`. A 90-digit solve and bisection propose
780 rows of values on the \(10^{-30}\) grid. Only the
integer witnesses are used in the proof.

On \(c=(j+w)/4,\ 0\le w\le1\), interpolate b for G or
z otherwise, here denoted by a, and all coordinates of q
at \(w=0,1/8,\ldots,1\). Their degrees are at most eight.
Then \(zq\) has degree at most 18. Squared residuals
and \(aF\) have degree at most 36, after clearing the
pole analytically. On each quarter in w, the Bernstein
basis of degree 36 is nonnegative and sums to one. Its
coefficient extrema enclose the polynomial throughout
the closed cell. Use the upper bound on z in each positive
denominator \(D_*-z\), the lower bound on a in
\(|aF|/a\), and separate upper bounds on the squared
norms in each of the 30 high kinetic shells. Round up
the three terms \(|F|,\epsilon_{n\le20},\epsilon_{n>20}\)
separately in units \(10^{-24}\) before adding.

One desktop reader multiplies integer polynomials in the
power basis, changes variables and elevates. An independent
Kimi K3.1 Pro reader via Pi evaluates the forms at 37
points per cell and reconstructs the degree-36 Bernstein
coefficients by exact cardinal interpolation. Both use
the same fixed witnesses. Every one of 384 rows agrees.
Both constant and linear elevation controls pass.

The following entries are upper bounds on the largest
registered error sum for each type, before the G factor
and rounded up further for display. All maxima occur
on the last cell \([31/16,2]\).

| Maximum i | G | A | E | T | Certified through c |
|---:|---:|---:|---:|---:|---:|
| 3 | 9.934e-5 | 4.578e-3 | 1.100e-3 | 1.818e-3 | 13/16 |
| 4 | 5.292e-7 | 2.728e-5 | 3.786e-6 | 5.778e-6 | 2 |
| 5 | 3.363e-7 | 1.759e-5 | 1.048e-6 | 9.331e-7 | 2 |

All 384 high-shell bounds are nonzero. In the last A cell
at cap five, the above-20 contribution alone is
\(1.6308343720012977771\cdot10^{-5}\) after outward
rounding, out of \(1.7587052227037570193\cdot10^{-5}\).
It accounts for more than 92 percent of this bound.
This is a split of an upper bound, not an attribution
of the unknown actual energy error.

For caps four and five take the common energy tolerances
\[
        e_0=1.025\cdot10^{-7},\qquad e_X=2.728\cdot10^{-5}.
                                                                    \tag{4}
\]
Each error is one-sided, also after sorting. It follows
that \(|\Delta'-\Delta|\le\max(e_0,e_X)\) by subtracting
two nonnegative errors. The registered tolerances alone
would give \(e_0=3.9\cdot10^{-7}\) and
\(e_X=3.9\cdot10^{-5}\) on all passing cells.

## 3. From seven Ritz roots to an untruncated trace

Write \(T(p)\) for the unshifted sum of heat weights
after the first seven. The signed K5c2 forms at \(c=2\)
also apply throughout the interval by affine interpolation.
There are 16 free labels at 9, nine at 12, and twelve at
13. This follows from the differences of the dimensions
8,161, 8,145, 8,136 and 8,124 on restricting successively
to \(K\ge9,12,13,15\) in K5c2, with those low shell
labels identified in the K5c1 graph. Only the combined
count 21 between 12 and 15 will be needed. The min-max
argument of [K5c4b](YM-R428c-opencube-heat.md) gives
\[
 \begin{aligned}
 T(p)&\le16e^{-p\gamma(c)}+21e^{-649p/64}
                +30388e^{-387p/32}+H(p),\\
 H(p)&=\frac{50}{49}{37\choose11} e^{-41p}.                     \tag{5}
 \end{aligned}
\]
Here \(\gamma(c)\) is linear between consecutive half-integers
starting at zero with values
\(9,543/64,253/32,231/32,411/64\). It is at least
\(\gamma\). Restricting to \(K\ge k\) excludes exactly
the free rank below k, regardless of interacting eigenvectors.
Thus each ordered free word can be charged a lower energy
from the corresponding restriction. For the third term
take the entire size of the K5c1 graph as an overcount.
For degree \(n\ge26\) even, \(2K\ge5n-24\) and
\(H\ge K-12\) as forms. There are at most
\({n+11\choose11}\) words at degree n, each with a unique
invariant. The majorants for successive even n have ratio
at most \(39\cdot38\, e^{-5p}/(28\cdot27)<1/50\)
for \(p\ge2\). This proves the last term. The word
assignment is by ordered energies, not a projection of
interacting heat weight onto free shells.

The vacuum energy is nonpositive, so the total denominator
is at least one. Each true excitation in the first six
is greater than three. By \(1-e^{-y}\le y\) we obtain
\[
 1-W_0\le pe_0,\qquad 1-W_X\le pe_X,\qquad
 1-W\le pe_0+6pe^{-3p}e_X+T(p).
\]
At \(p=2\) the right side of (5) is below
\(52\cdot10^{-6}\), using \(e^3>20,\ e^2>7\)
and \(e^{27/32}>2\). At 256 it is below \(10^{-20}\).
The displayed majorant for \(1-W\) with (5) substituted
is convex on \([2,256]\), including the term \(pe^{-3p}\).
Evaluation at both endpoints with (4) gives (1). The same
argument with the looser registered tolerances gives the
primary K5c4b criteria on every passing interval including
that of cap three.

### A shorter period for all the excited heat weight

This is an analytic refinement after setting the primary
tests. An independent Sol derivation suggested the following
three probes. Use
\[
     z_b=6-r_b c^2,\qquad
         (r_A,r_E,r_T)=(3/20,7/40,37/200).
\]
The free resolvent \(m_b(0,z)\) in K5c2 is the sum of the
four weights
\[
 ((4+g)/16,(h-g)/4,3(4+g)/16,1/4),\qquad
 (g,h)=(4,6),(-2,0),(0,0)
\]
divided respectively by \(9-z,12-z,13-z,16-z\).
At \(z=27/5,53/10,263/50\) for the corresponding types,
direct substitution gives \(m_b(0,z)-3\delta/(2z)>r_b\).
This expression is increasing in z. The signed link flip
and resolvent convexity give \(m_b(c,z)\ge m_b(0,z)\)
throughout this range. Hence \(f_b(z_b)\le0\) and the
actual positive energies satisfy \(E_b\le z_b\).

On each segment \(\gamma(c)-z_b(c)\) decreases to at least
its value at two. The smallest downward slope magnitude
of the floor is \(33/32\) and the largest opposing slope
is \(37/50\). The three differences at two are greater
than one. At \(p=5\) the first contribution in (5) divided
by the first six excited weights is therefore at most
\[
 \frac{16}{
   e^5\left(e^{7/64}+2e^{39/64}+3e^{259/320}\right)}
                 <\frac{16}{148\cdot11.4}<0.0095 .
\]
Positive Taylor sums through degrees 15 and four suffice
for the two factors. For the remaining contributions use
the coarser bound \(30388 e^{-649p/64}+H(p)\) for all
other omitted weights, since the graph has only that
many words through 24. Divide by \(6e^{-6p}\). At five
these terms sum to less than \(0.000012\), by
\(5065/148^4\) for the first and \(H(5)e^{30}/6\)
for the second. Every ratio majorant so obtained decays
from five at least as fast as \(e^{5-p}\). Thus the loss
in (2) is at most
\[
               pe_X+0.0096e^{5-p}.
\]
It is convex, below 0.01 at both endpoints, even with
the registered \(e_X=39\cdot10^{-6}\). This proves (2)
including the registered subinterval. These estimates
do not decide the analogous assertion at four.

## 4. Replay and dependencies

Use the absolute SRC path
`ledger/evidence/YM-R428c/uniform` under the program,
a fresh directory and the K5c7a matched `primary.txt`
as RES. Follow the usual machine registration first.
The stored trial values allow a replay with no numerical
solve. To regenerate them replace the first command with
`python3 -I -B "$SRC/propose.py" "$RES" >trial.txt`.

```sh
cp "$SRC/trial.txt" trial.txt
python3 -I -B "$SRC/primary.py" certify "$RES" trial.txt >primary.txt
python3 -I -B "$SRC/independent.py" "$RES" trial.txt >independent.txt
python3 -I -B "$SRC/primary.py" compare >verify.log
sha256sum -c "$SRC/results.sha256"
```

The [cell table](../ledger/evidence/YM-R428c/uniform/primary.txt)
and [integer witnesses](../ledger/evidence/YM-R428c/uniform/trial.txt)
are the compact record. The exact readers took separate
routes through the polynomial algebra. Both still rely on
the K5c7a normalization and common physical inequalities.
The small final rank excludes the cost of constructing
the training states and the independent residual checks.
