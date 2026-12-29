# YM-SEED71qvzxa. One finite list for all later thermal weights

## Result

**Fixed spatial box throughout.** Choose the fundamental SU(2) Wilson
transfer T on the spatial cube of side \(2m\), with probability Haar,
averaged over the site gauges. One may also project onto the sector
even under translation by m in one specified spatial direction.
Varying the temporal length j below leaves this box, the coupling
and the sector fixed. In particular \(K_j\) below uses spatial side
\(2m\) even when \(j\ne m\). These statements do not control the
sequence of boxes with spatial side \(2j\).

Use natural logarithms. Write \(\lambda=\|T\|\) and list the positive
eigenvalues of \(T/\lambda\) in decreasing order with multiplicities,
\(1=u_1>u_2\ge\cdots\), padding a finite list with zeros. Put
\[
     N=(2m)^3,\quad W=\beta N,\quad b=\lceil\beta^4\rceil,\qquad
     M_j=\sum_i u_i^j=1+S_j,\quad K_j=2\log M_j-\log M_{2j}.
\]
Take rational \(\beta\), \(\log m\asymp\beta\to\infty\), and the
SEED71qvzx algorithm at \(v=\lceil100 W\rceil\). For real \(j\ge b\)
write \(z=j/b\). Powers at real times are spectral powers with
\(0^z=0\). The literal periodic Wilson integral uses integer j.

From the one selected pencil obtain a finite nonincreasing list
\(1=y_1>y_2\ge\cdots\ge0\), extended by zeros. It can be rational.
Define
\[
  X_i(j)=u_i^j,\quad Y_i(j)=y_i^z,\qquad
  \widehat M_j=\sum_iY_i(j)=1+\widehat S_j,\quad
  \widehat K_j=2\log\widehat M_j-\log\widehat M_{2j}.
\]
For all sufficiently large regulators in this regime the following
bounds hold.

1. The vacuum-normalized list satisfies
   \[
       \sup_{j\ge b}\|X(j)-Y(j)\|_1+
          \int_b^\infty\|X'(j)-Y'(j)\|_1\,dj\le e^{-61W}.          \tag{1}
   \]
   The bound with \(e^{-60W}\) holds separately for the normalized
   probabilities \(X/M,\ Y/\widehat M\), and for each of
   \(\log M,\ K\) compared to its approximation. For scalar functions
   use absolute value. These are differences of derivatives in the
   time variable, with no change to the transfer.
2. The **excited** list, counting from index 2, and the cost obey
   \[
       \frac{\sum_{i>1}|X_i(j)-Y_i(j)|}{S_j}
         +\frac{|K_j-\widehat K_j|}{K_j}\le e^{-16W},
                     \qquad 1\le j/b\le e^{50W}.                   \tag{2}
   \]
   In particular the same relative tolerance applies to \(S_j\).
3. For the one-step logarithmic gap \(g=-\log u_2\) the estimate
   \(\widehat g=-b^{-1}\log y_2\) satisfies
   \[
                   |\widehat g-g|/g\le e^{-60W}.                  \tag{3}
   \]
   The same estimate applies to \(1-u_2\) using \(1-y_2^{1/b}\),
   and to \(mg\) using \(m\widehat g\). These are finite-box
   relative accuracies. The elementary lower bound on g used to
   prove them tends to zero exponentially in \(\beta N\).

The list uses the cost bounds of SEED71qvzx §7 with the same hypotheses.
It encodes functions of the time variable. A separate query can evaluate any time in (2).

## Labels

**Conjectured** pending independent review. **Source-claims** for
the deterministic algorithm and its costs in SEED71qvzx. The
calculation below uses its finite weight estimate at exactly one
time. The additional short-period estimates enter only the cost
comparison. Paper only.

## Evidence and dependencies

Use commit `19c482e7f6a5fac1a302b31c59b7ab58d4544509`.
SEED71qvzx §§1–6 supply the transfer, pencil and ordered losses.
SEED71qvzsa §1 gives the elementary oscillation bound repeated
below. SEED71qvzq (1) gives stronger low-energy population estimates
under its inputs. Here a removed-plaquette trial suffices.

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED71qvzx-deterministic-thermal-count SEED71qvzsa-uniform-vacuum SEED71qvzq-lower-count
do
    git show 19c482e7f:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. Absolute error at the starting time

Let \(x_i=u_i^b\), and first use the exact pencil values
\(y_i^*=a_i/a_1\) from SEED71qvzx §4. Set
\(\eta=2^{-v}/16\). By that note's (9) and its ordered one-sided
comparison at \(j=b\), there is a common \(q=(\xi_1/\lambda)^b\)
such that
\[
  1-\eta\le q\le1,\qquad qy_i^*\le x_i,\qquad
  0\le M_b-q\sum_i y_i^*\le\eta M_b .
\]
Only the list \(y^*\) is needed. In particular
\[
        \|x-y^*\|_1\le\eta M_b+(1-q)\sum_i y_i^*
                     \le\frac{2\eta}{1-\eta}M_b .                  \tag{4}
\]
For an a posteriori bound one can substitute
\(M_b\le\sum_i y_i^*/(1-\eta)\) on the right. Paying the absolute
error here matters because the weight left after deleting the first
mode can be tiny.

Even the elementary bound \(\log M_b=O(N\log\beta)=o(W)\)
suffices for (4). Indeed \(M_b\le M_1\le1/\lambda\) by the
diagonal kernel bound. In \(\langle1,T1\rangle\) restrict the
two layers of spatial links and the temporal links to chord balls
of radius \(\beta^{-1/2}\) about the identity. The \(7N\) balls
have Haar masses at least \(c\beta^{-3/2}\) each. Every face
chord is at most \(4/\sqrt\beta\), giving total scaled action at
most \(48N\) including the magnetic half weights. The optional
translation leaves the constant test unchanged. This proves the
claimed bound on \(1/\lambda\).

If desired round the ordered list with a further total absolute
error at most \(2^{-v}\), preserving the top entry 1. For example
use the lower endpoints of certified ratio intervals of width
\(2^{-v}/k\) for a pencil of side k, clamped to \([0,1]\) and
sorted. Sorting cannot increase the summed distance to the sorted
target, by uncrossing pairs. SEED71qvzx §6 permits dyadic endpoints
at this precision with polynomial overhead in the same parameters.
Either list y now satisfies
\[
                 \Delta=\|x-y\|_1\le e^{-68W},                    \tag{5}
\]
since \(100\log 2>68\). In particular
\(\log\widehat M_b=o(W)\).

### 2. Two crude bounds on the first excitation

For \(\beta\ge1,\ m\ge2\) in either sector we claim
\[
           e^{-64\beta}(4\mathrm e)^{-4}
                        \le u_2\le 1-e^{-6W}.                     \tag{6}
\]
First write the projected kernel as
\(T(X,Y)=a(X)D(X,Y)a(Y)\), where a is the spatial magnetic
half weight. The electric part, including the averages, obeys
\(e^{-6W}\le D\le1\). The kernel is continuous and strictly
positive, with a simple positive unit Perron vector \(\varphi\).
Indeed the compact positive semidefinite operator has a top vector,
and replacing a real sign-changing vector by its absolute value
strictly improves its quadratic form. The eigenfunction equation
then gives strict positivity and continuity. Orthogonality excludes
a second top vector.

The transition with density \(T(X,Y)\varphi(Y)/(\lambda\varphi(X))\)
minorizes \(e^{-6W}\) times the probability with density proportional
to \(a(Y)\varphi(Y)\), by bounding its row normalizer above. Thus
the oscillation of a bounded real function contracts by a factor
at most \(1-e^{-6W}\). A nonzero excited eigenvalue has a continuous
real eigenfunction whose ratio to \(\varphi\) is bounded and
nonconstant. Apply this contraction to that ratio.

For the other direction use a spatial square and its translate
by m in an axis perpendicular to it. If the even sector is selected
use its specified translation axis. The eight boundary links form
a set B of distinct link variables. Delete **only** the magnetic
faces incident to any of these links, counting each face once.
There are at most 32, since each spatial link belongs to four
spatial squares. Call the resulting transfer Y, with the original
projections. For the product V of the deleted half weights,
\[
       T=VYV,\qquad e^{-32\beta}\le V\le1.
\]
The deleted set is translation invariant under this half shift,
and V is gauge invariant. Comparing \(Y^{1/2}V^2Y^{1/2}\) with
Y shows
\[
         e^{-64\beta}\lambda_i(Y)\le \lambda_i(T)\le\lambda_i(Y)
\]
by the min-max principle and equality of the nonzero spectra of
the two congruences.

Before projection the deleted transfer factors into eight free
single-link electric kernels and a transfer on the remaining
links. The remaining kernel is positive semidefinite and strictly
positive pointwise. Its simple positive top vector is invariant
under the induced site gauges and the half translation by uniqueness.
The product with the constant vector on B is therefore a top
vector that survives both projections. In this argument the
action of a site gauge on the product is diagonal in the sense
that the same site rotations act on both sets of links. There is
no independent averaging of gauges on the two sets.

Multiply this top vector by the sum of the two real plaquette
half traces on B. The result is nonzero, invariant, even and
orthogonal to the top vector by independent link Haar integrals
on B. Each summand is linear in each of its four links separately,
including inverted links in quaternion coordinates. A single-link
electric kernel acts on real linear functions with ratio to its
constant eigenvalue
\[
       A(\beta)=
       \frac{\int t e^{\beta t}\,d\nu(t)}
            {\int e^{\beta t}\,d\nu(t)},
\]
where \(\nu\) is the law of one coordinate of a uniform unit
quaternion. This follows by rotations fixing the input link.
Both summands therefore have eigenvalue \(\|Y\|A(\beta)^4\).
The derivative of A is a variance, and at \(\beta=1\) the numerator
is \(\int t\sinh t\,d\nu\ge\int t^2\,d\nu=1/4\), with denominator
at most \(\mathrm e\). The comparison of the first two eigenvalues
proves (6).

In particular \(x_2\ge\exp[-(64\beta+10)b]\ge e^{-W}\)
eventually since \(b=o(N)\). From (5)–(6),
\[
     y_2\ge e^{-W}/2,\qquad
     \max(x_2,y_2)\le 1-\gamma,\qquad
     \gamma=\tfrac12 e^{-6W}.                                     \tag{7}
\]
Thus the computed list contains at least two positive entries,
and the first is isolated.

### 3. Uniform passage to every later time

Use z as the time variable in this section. For any two bases
\(a,c\in[0,1-\gamma]\) and \(z\ge1\),
\[
          |a^z-c^z|\le z(1-\gamma)^{z-1}|a-c|
                            \le \gamma^{-1}|a-c| .
\]
The last bound follows by maximizing \(z e^{-\gamma(z-1)}\).
The difference has constant sign, tends to zero, and has at
most one turning point. For positive unequal bases the derivative
vanishes only when \((a/c)^z=\log c/\log a\). With one zero
base it is monotone. Hence the integrated absolute derivative
of the difference is at most twice its maximum absolute value.
The first entry of both lists stays identically 1. With
\(X=X(bz),\,Y=Y(bz)\), writing dots for z derivatives,
\[
 A_0:=\sup_{z\ge1}\|X-Y\|_1\le\Delta/\gamma,\qquad
 A_1:=\int_1^\infty\|\dot X-\dot Y\|_1\,dz\le 2\Delta/\gamma.
\]
The sum of the absolute derivatives of the excited components
integrates to their total weight at \(z=1\), by monotonicity
and Tonelli. Differentiation on compact subintervals of \(z>1\)
is justified by summability at 1. Here the true trace at time 1
in lattice units is also finite and \(b>1\), so even the right
derivative at \(z=1\) is summable. Changing variables back to j
leaves integrated absolute derivatives unchanged. This proves (1).

Write \(M=M_{bz}\), \(\widehat M=\widehat M_{bz}\). The
difference \(\log M-\log\widehat M\) is
\[
    (M-\widehat M)\int_0^1
                [(1-r)\widehat M+r M]^{-1}\,dr .
\]
The integral is increasing and bounded by 1. The supremum plus
integrated derivative norm of the difference is therefore at
most \(2A_0+A_1\). The operation \(f(z)\mapsto2f(z)-f(2z)\)
costs at most a further factor three.

For \(P=X/M,\ \widehat P=Y/\widehat M\), write
\[
 P-\widehat P=\frac{X-Y}{M}-
                         \widehat P\,\frac{M-\widehat M}{M}.
\]
The supremum of \(\|P-\widehat P\|_1\) is at most \(2A_0\). The integrated
derivative norm is at most
\(2(A_1+A_0)+2A_0\log\widehat M_b\). Indeed \(1/M\) has total
variation at most one, and
\(\|\dot{\widehat P}\|_1\le-2\dot{\widehat M}/\widehat M\)
by componentwise monotonicity of Y. Equations (5), (7) and
\(\log\widehat M_b=o(W)\) give the stated bounds.

### 4. Relative accuracy and the gap

For the excited list retain the actual largest base
\(L=\max(x_2,y_2)\). For all \(z\ge1\),
\[
  \sum_{i>1}|x_i^z-y_i^z|\le z L^{z-1}\Delta,\qquad
          \max(S_{bz},\widehat S_{bz})\ge L^z .
\]
At \(1\le z\le2e^{50W}\) the relative error against the larger
sum is thus at most \(2e^{-17W}\) by (5) and (7). Changing to
the true denominator costs at most a further factor two. Put
\(\delta=4e^{-17W}\). Then
\[
   |\log\widehat M_{bz}-\log M_{bz}|\le\delta\log M_{bz}
\]
by concavity of \(\log(1+s)\) and its value zero at zero.
For \(z\le e^{50W}\) both z and \(2z\) qualify. Since
\(\log M_{2bz}\le\log M_{bz}\le K_{bz}\), the relative K error
is at most \(3\delta\), proving (2).

For the gap,
\[
    |\widehat g-g|\le \frac{|x_2-y_2|}{b\min(x_2,y_2)}
                      \le 2e^{-67W}/b,\qquad
    g\ge 1-u_2\ge e^{-6W}.
\]
The function \(1-e^{-g}\) has derivative at most one, proving
all of (3).

There is a useful all-time relative version after taking a root.
For \(z\ge1\) the reverse triangle inequality in sequence \(\ell^z\)
gives
\[
 \left|S_{bz}^{1/z}-\widehat S_{bz}^{1/z}\right|
       \le\|(x_i-y_i)_{i>1}\|_z\le\Delta .
\]
The two bases on the left are at least \(e^{-W}/2\). Thus the
intensive quantity \(j^{-1}\log S_j\) has uniform absolute error
at most \(2e^{-67W}/b\) for **all** \(j\ge b\). Its limit as
\(j\to\infty\) is \(-g\) by the maximum-norm limit, with the
analogous assertion for the finite list.

### 5. Evaluation and scope

The rate of SEED71qvzx (1)–(3) pays for the list under the same
input hypotheses. The extra rounding in §1 adds only polynomial
cost in the parameters of its §6. Real powers describe functions
encoded by that list. For a separate query at rational z,
evaluation must also pay for the query and requested output.
For example in (2) one can use logarithms or binary mantissas
with integer exponents to represent very small positive answers.
Writing all leading zeros after a fixed radix point can itself
take far more space.

For clarity, an evaluation at \(1\le z\le2 e^{50W}\) to relative
tolerance \(e^{-20W}\) for the positive approximate sums can use
polynomial work in k, m, the parameters of SEED71qvzx §6 and
the bit length of z. Handle the vacuum entry 1 separately. For a
rational list first compute the logs of its positive excited
entries, multiply by z, and subtract the largest excited log
weight. The extra log precision for multiplication
is \(O(W)\) bits. Compute the resulting exponentials on the
bounded range down to \(-C(W+\log(k+1))\) for a sufficiently
large absolute C. Omitting smaller scaled terms costs at most
\(k e^{-C(W+\log(k+1))}\) relative to a sum at least one.
Use interval arithmetic with slack at that cutoff. Binary
scaling and the logarithm series of SEED71qvzx §6, and Taylor
bounds for exponentials on these intervals, suffice. The largest
log weight itself has polynomial bit length at the required
absolute log precision because z is given in binary and the
positive list entries have polynomial bit lengths. To compute
\(\log(1+s)\) for tiny s one can evaluate \(\log(1+s)/s\)
by its series for \(s\le1/2\), keeping the leading factor s
separately. The subtraction for K loses at most a constant
factor by monotonicity of \(\widehat M\). The estimates (1)–(3)
refer to the exact functions of the finite list. Numerical
evaluation errors are additional.

## Not done / not checked

**GAP.** The estimate does not bound the numerical value of the
physical excited count by a small constant or the physical gap
away from zero uniformly. No individual energy basis is recovered
by matching sorted multiplicities. A very long time on this one
torus does not replace the ordered spatial and cutoff returns.
At arbitrarily late times the errors in (1) are absolute. A
nonzero error in the fitted first gap can amplify a relative
error without bound as time increases.
