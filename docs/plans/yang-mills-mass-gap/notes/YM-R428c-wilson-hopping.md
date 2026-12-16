# YM-R428c C7a. Two distinct temporal sign reversals in the Wilson plaquette band

## Result

Take the symmetric physical SU(2) Wilson transfer
on a periodic spatial cube of even side \(L\ge6\).
Write t for the temporal coupling, s for the spatial
coupling, \(x=I_2(t)/I_1(t)\), \(w=I_3(t)/I_2(t)\),
\(\kappa=-\log x\) and \(l=-\log(xw)\).
The free first band has cost \(4\kappa\) in
temporal lattice units. In the quadratic coefficient
of its **vacuum-subtracted log energies in s** let
m denote the lowest eigenvalue, a the mean, b
the hopping coefficient and h the highest eigenvalue.

Conditional on the coefficient calculation in K6
at `37670cf0`, there are precisely two positive
sign thresholds of the specified edge and mean,
independent of the spatial side in this family.
The following intervals have strict endpoints,
\[
 \begin{aligned}
    1.306380097700099625&<t_m<1.306380097700099626,\\
    2.364703744459057769&<t_a<2.364703744459057770 .
 \end{aligned}
\]

| t | m | a | h |
|---|---|---|---|
| \(0<t<t_m\) | positive | positive | positive |
| \(t_m<t<t_a\) | negative | positive | positive |
| \(t_a<t\) | negative | negative | positive |

At its own threshold the entry vanishes with
strictly negative derivative. Throughout, \(b<0\).
This is about the initial response to spatial
interaction. A threshold for a shift away from
\(4\kappa\) is not a zero of the gap or a phase
transition. The following few values are rounded
for readability.

| t | lowest m | mean a | highest h |
|---:|---:|---:|---:|
| 0.25 | 0.119200291 | 0.122103546 | 0.123071298 |
| 1 | 0.044484861 | 0.085488364 | 0.099156198 |
| 2 | −0.102384174 | 0.019280334 | 0.059835170 |
| 2.3898 | −0.154340765 | −0.001194886 | 0.049853741 |
| 4 | −0.322325122 | −0.050797508 | 0.039711696 |
| 64 | −5.369509752 | −0.832417435 | 0.679946670 |

At \(t=2.3898\) even the magnitude of the mean
response is a poor surrogate for the lowest one.

## Labels

**Reproduced** for the scalar signs, root brackets,
grid and interval arithmetic in two independent
implementations. **Conjectured** for the application
to this physical band pending the cited proof reviews.
No finite nonzero s remainder or continuum inference
is included here.

## Evidence

### 1. Coefficients and extremal momenta

Use \(F(z)=z/(1-z)\) and write
\[
 U=F(x^4),\quad V=F(x^2),\quad W=F(x^3w),\quad Y=F(w^4).
\]
K6 (2) gives
\[
 \begin{split}
 a&=1/8+7U/2-3V/4-9W/4-Y/4,\\
 b&=U/4-V/16-3W/16,\qquad m=a+12b,\quad h=a-4b.
 \end{split}
\]
Indeed \(\phi(y)=\coth(y/2)/2=1/2+F(e^{-y})\).
In the four terms the positive costs are
\(4\kappa,2\kappa,2\kappa+l,4l-4\kappa\).
The adjacency matrix G has largest eigenvalue
12 at zero and smallest \(-4\) at
\((\pi,\pi,\pi)\) by its unsigned incidence
factorization and the two symbols at these momenta.
Both grid points occur on every stipulated torus.
Its diagonal is zero. Since \(l\le8\kappa/3\),
strict convexity and decrease of \(\phi\) give
\(\phi(2\kappa)+3\phi(2\kappa+l)>4\phi(4\kappa)\)
as in K8a at `482104f7`. Hence \(b<0\), and the
matrix \(a\mathbf1+bG\) gives the listed extrema
and mean. The variable \(\xi\) instead of s would
multiply all shifts by \(((1-x^4)/8)^2\).
The free endpoint \(t\downarrow0\) gives a, m
and h tending to \(1/8\) and b to zero. As
\(t\to\infty\), \((a,b,m,h)/t\) tends to
\((-11/840,-1/168,-71/840,9/840)\), using
\(t\kappa\to3/2,\ tl\to4\) in K6.

### 2. Lower edge

Both x and w strictly increase from zero to one
by K3a at `92d59987`. For \(0<x\le3/8\),
\[
     m=1/8+13U/2-3V/2-9W/2-Y/4
\]
has negative t derivative. In fact the derivative
of the U term with respect to x is smaller than
that of \(3V/2\), exactly when
\(26x^2<3(1+x^2)^2\). This holds throughout that
interval since \(x/(1+x^2)\) increases there.
The W and Y terms decrease m further.

For \(x\ge3/8\), \(l<8\kappa/3\) implies
\(w>x^{5/3}\), so that \(x^3w>x^5\).
Use \(W>F(x^5)\) and drop \(-Y/4\).
Multiplying this upper for m by
\(8(1-x^4)(1-x^5)\) gives
\[
                  P(x)=1-12x^2+39x^4-37x^5+12x^7-3x^9 .
\]
Here \(P(1)=0\). On each of the eight intervals
\([A,B]=[(24+5j)/64,(29+5j)/64]\) for \(0\le j<8\),
all nine coefficients of
\[
      64^8(1+y)^8\,(P/(1-x))((A+By)/(1+y))
\]
are negative. The largest of the 72 integers
is \(-80420393713664\). Positive y covers the
interior and the two endpoint signs follow from
the constant and leading coefficients. This proves
\(m<0\) on \(3/8\le x<1\). The small-x derivative
and the limit at zero give exactly one simple
positive root in t.

### 3. Mean and upper edge outside the middle interval

For \(x\le3/8\) we have \(w<x\) by K3a, so
\(W,Y\le U\). Thus \(a\ge1/8-3V/4+U>0\)
and \(h>a\). The checked \(x(1)<3/8\) covers
\(t\le1\).

For \(t\ge64\) put \(v=l/\kappa\).
For clarity the bounds used are
\[
                  \kappa\le1/42,\qquad 263/100\le v\le8/3.
\]
To see the first, the Bessel equation in K3a gives
\(\kappa'=3/t-2\sinh\kappa\).
The function \(y=\operatorname{asinh}((3/2)/(t-1))\)
is a supersolution for \(t>1\), since
\(t\le2\sqrt{(t-1)^2+9/4}\). It starts above
\(\kappa\) as \(t\downarrow1\), so comparison
gives \(\kappa\le3/(2(t-1))\). Next
\(-\log w\ge\operatorname{asinh}(5/(2t))\)
by K3a. Using \(\operatorname{asinh} z\ge z-z^3/6\)
for \(z\ge0\) gives
\[
 v\ge1+\tfrac53(63/64)(1-25/(24\cdot64^2))
                    =5536917/2097152 >263/100.
\]
The upper on v is K3a.

For positive y use \(1/y\le\phi(y)\le1/y+y/12\).
For the upper, set \(r=y/2\), multiply by
\(r\sinh r\) and compare the series for
\((1+r^2/3)\sinh r\) and \(r\cosh r\).
The coefficient difference at degree \(2j+1\)
for \(j\ge1\), multiplied by \((2j+1)!\),
is \(4j(j-1)/3\). The lower follows from
\(\tanh r\le r\).
Apply these inequalities to the \(\phi\) expressions
for a and h. In \(\kappa a\) use \(v=8/3\)
in the negative reciprocal terms and charge
\(14\kappa^2/12\) for the positive error.
In \(\kappa h\) use \(v=263/100\) in the negative
reciprocal terms and charge the negative error
at the largest v and \(\kappa\). The resulting
bounds, evaluated exactly, are
\[
       \kappa a\le-41/2160,\qquad
       \kappa h\ge58592665/4792583376 .
\]

### 4. Middle interval and root brackets

Use increasing x and w to enclose each on a closed
time interval by the outer values at its endpoints.
The independent formulas for a, h and m combine
like terms before interval evaluation.
The design starts with the six intervals
\([2^j,2^{j+1}]\), \(0\le j<6\), and bisects
until a positive lower for h and one of the
following holds, in this precedence order.

| Tag | Test | Closed cells |
|---|---|---:|
| A | positive lower for a | 10 |
| B | negative upper for a | 205 |
| D | negative upper for \(a'\) | 10 |
| X | unresolved at maximum depth | 0 |

Use \(x'=1-x^2-3x/t,\ w'=1-w^2-5w/t\), with
nonnegative lower bounds, and for the last test
use
\[
 \frac{14x^3x'}{(1-x^4)^2}
 -\frac{3xx'}{2(1-x^2)^2}
 -\frac{9(3x^2x'w+x^3w')}{4(1-x^3w)^2}
 -\frac{w^3w'}{(1-w^4)^2}.
\]
The two readers agree on every endpoint. Adjacent
endpoints overlap exactly and the union is \([1,64]\).
Every possible zero of a thus has strictly negative
derivative. Since a starts positive and ends negative,
there is just one zero. Indeed all such zeros are
isolated, cannot accumulate on this closed interval
and have the same downward orientation. This argument
does not assert strict monotonicity everywhere.
The checks of h are separate from the ones for a.
Bisection on the integer mesh \(10^{-18}\) gives
the two brackets in the statement, with strict
signs even at the final mesh neighbors.

### 5. Reproduction and exclusions

The registration is `dfc3dd53` and both sources
were frozen at `c32f546d`. The first reader starts
at high Bessel index with ratio interval \([0,1]\)
and iterates the decreasing fractional-linear
backward recursion, rounding out at \(10^{-70}\).
A Claude Sonnet reader uses the positive Bessel
series for orders one through three. It omits
from index K onward and charges the first omitted
term divided by one minus the next term ratio,
which bounds the whole tail since the ratios
decrease. Both first certify the same floors of
\(10^{30} x,10^{30} w\) and expand them to closed
intervals of width \(10^{-30}\). All subsequent
decisions use rational arithmetic.

The 382 matching records comprise 8 polynomial
rows, one large-t row, 12 grid rows, 225 interval
rows and 136 root sign probes. The coarser ratio
floors agree with K3a. All six predictions in
the design passed. Dropping the repeated adjoint
channel changes the sign of the computed mean
at \(t=256\). Dropping one of the twelve neighbors
changes the minimum by a nonzero b on every
tested row. Neither operation defines the physical
coefficient. A printed signed floor k of a grid
shift encloses the shift between \(k/10^{18}\)
and \((k+1)/10^{18}\), including for negative k.

Replay from `ledger/evidence/YM-R428c/hopping`
with Python 3.10 or later, assertions enabled, and
OUT an existing absolute directory with K3a's
`radial/producer.txt` as a sibling input. The
K3a digest is checked. The compact reference output
`certificate.txt` stores one copy of the two
identical arithmetic streams.

```sh
python3 -I -B hopping.py create > "$OUT/producer.txt"
python3 -I -B independent.py > "$OUT/independent.txt"
python3 -I -B hopping.py verify "$OUT" > "$OUT/verify.log"
cmp certificate.txt "$OUT/producer.txt"
HASHFILE="$PWD/results.sha256"
(cd "$OUT" && sha256sum -c "$HASHFILE")
```

## Limits

The coefficients describe a periodic spatial cube
whose first band consists of elementary squares.
At side two winding states intervene. The open
cube has different neighbors. Neither C5b nor
K5c5 should be substituted into these formulas.
This calculation treats the limit \(s\to0\)
at fixed t. Inferring the sign of the actual
shift when t and s vary together requires an
additional uniform argument.
