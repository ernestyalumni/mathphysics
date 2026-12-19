# YM-R552bu. Removing the heat input by qualitative bridge overlap

## Result

In R552bs one can replace thermal compactness by excluding
a common nonconstant binary answer at a finite hierarchy
of longer bridges. Only the shortest three-step angle
needs the quantitative threshold \(1/2\). The larger
intervals may have arbitrarily poor constants. A sufficient
positive replica test is a fractional overlap at exponents
approaching zero, in the order specified below.
The required Wilson estimates remain open.

## Labels

**Conjectured** pending review. **Source-claims** as in R552bs.
The overlapping conditional variance method also appears
in CMV6a and R552bi Section 3. The reduction here exploits
the sampled Wilson cycle and uses qualitative tests on
two individual internal slices.

## Evidence

### 1. An exact hierarchy on the sampled circle

Use the grid and transfer of R552bs `300f718e4` at each
sufficiently large fixed issued period, keeping its input 2
for every consecutive triple of spacings. Retain slice zero.
Cut the cycle at that pin into an interval of \(m\) steps
with equal endpoints. At every node with \(n\ge3\) steps
put \(s=\lfloor n/3\rfloor\). In coordinates starting
at that interval's left endpoint, take children
\([0,n-s]\) and \([s,n]\), both of length \(n-s\).
Stop at length two. There are \(O(\log m)\) different
step counts along the tree since \(s\ge n/5\).
All positions and their actual rounded durations are
included. Only the step counts are being counted here.

Let \(W\) denote all sampled coordinates outside the open
interval, including the endpoint values \(x,y\).
Write \(U=X_s,\ V=X_{n-s}\) in interval indexing.
Given \(W\) their joint law \(J_{x,y}\) is R552bs (1)
with \(a,b,c\) the durations of the three successive
pieces ending at \(s,n-s,n\). At the root \(x=y\);
sample that common value from its true diagonal marginal
\(K_P(x,x)\,dx/S(P)\). There is no second independent pin.
In other nodes use the actual two-end marginal.
Write \(R_{x,y}\) for the product of the two marginals
of \(J_{x,y}\).

Here is the qualitative condition at each node. For
arbitrary binary tests \(p(W,U),q(W,V)\), including
sequences varying with cutoff, require along every
cutoff subsequence
\[
       \mathbb E_J |p-q|\to0
                \quad\Longrightarrow\quad
                   \mathbb E_R |p-q|\to0 .                       \tag{1}
\]
The two expectations include the same actual exterior.
For binary answers the product disagreement is the sum
of their conditional variances and the squared difference
of their conditional means, averaged over that exterior.
Thus (1) prohibits a nonconstant answer reproducible on
both inner slices with vanishing error, beyond what was
already known outside. At \(n=3\) the angle input used
in R552bs implies (1). More generally any fixed coefficient
\(\rho_I<1\) for that node with vanishing mean defect in
the same conditional angle test suffices. Indeed
\(\mathbb E_J|p-q|\ge (1-\rho_I)\mathbb E_R|p-q|-2\mathbb E e\)
by expanding the square and using twice the geometric
mean at most the sum. For all positions including a
root of length three the conditional formula uses the
actual pin layout.

### 2. Proof of the bounded-test implication

First (1) holds also for tests in \([0,1]\) if it holds
for binary tests. If the conclusion fails on a subsequence,
use the same level threshold on both tests. The mean
disagreement averaged over uniform thresholds is their
mean absolute distance under either law. On thresholds
with joint disagreement at most the square root of the
mean joint distance, all but a vanishing measure of
thresholds are available. Since the product disagreement
is at most one, some such threshold retains at least
half the positive lower bound after thinning the subsequence.
This contradicts (1). Affine rescaling allows any fixed
bounded real range.

Use real \(0\le F\le1\). At a node suppose the sum of
the mean single-slice resampling errors squared over its
interior tends to zero. Each resampling conditions on
**all** other sampled slices. We prove that the conditional
variance given \(W\) tends to zero in mean. The length-two
case is exactly the hypothesis. For a larger node induction
on both children gives \(L^2\) approximations \(A,B\)
of \(F\) by the conditional means on the two child exteriors.
These consist of \(W\) together with the left wing
\([1,s]\) or right wing \([n-s,n-1]\) respectively.
In particular \(\|A-B\|_2\to0\).

Given \(W,U,V\) the two wings are independent and each
depends in law only on its own inner endpoint and \(W\),
by the product of the transfer kernels. Thus for
\(p=\mathbb E[A\mid W,U]\), \(q=\mathbb E[B\mid W,V]\),
\[
   \mathbb E|A-B|^2=
       \mathbb E|A-p|^2+\mathbb E|B-q|^2+\mathbb E_J|p-q|^2.
\]
Apply (1) to \(p,q\). Their squared product distance tends
to zero since it is bounded above by their absolute
distance. It bounds the mean conditional variance of
\(p\) given \(W\). Since \(\|F-p\|_2\to0\), this proves
the induction step. At the root this is exactly the
qualitative conclusion R552br (2) needed by R552bs (6).
For complex bounded tests use both components. The rest
of that proof applies with the same quantitative exponent.

Conversely, if the bounded-test implication just proved
holds separately for the interiors of **all** the nodes,
then (1) follows there. Use \(F=p(W,U)\). Only the update
of \(U\) can contribute inside that interval, and it
costs at most the joint disagreement by predicting with
\(q(W,V)\). Hence \(\mathbb E{\rm Var}(p\mid W)\to0\).
The same holds for \(q\), and the two conditional means
agree asymptotically in \(L^2\) by Jensen. This proves
(1). This converse uses the collection of node statements,
not merely the root conclusion.

### 3. A positive replica alternative

At each node the actual Radon–Nikodym derivative against
the product, including the same exterior law, is
\[
     r=\frac{dJ}{dR}
     =\frac{K_b(U,V)K_{a+b+c}(x,y)}
              {K_{b+c}(U,y)K_{a+b}(x,V)} .                      \tag{2}
\]
Cancel the two marginal bridge densities. Every factor
is strictly positive at the regulators. The durations
match in numerator and denominator, so the ground scalar
cancels. For the product reading take **two** independent
bridges at the same outer pins and read \(U\) in the
first and \(V\) in the second. Do not use two independent
exteriors.

A sufficient condition for (1) is
\[
      \lim_{M\to\infty}\limsup_N
                       {\mathbb P}_R(r<e^{-M})=0 .               \tag{3}
\]
Indeed \(\mathbb E_R|p-q|\le e^M\mathbb E_J|p-q|+
{\mathbb P}_R(r<e^{-M})\) for binary tests. A bounded
reverse entropy \(\mathbb E_R[-\log r]\) suffices for
(3) since \(\mathbb E_R[(\log r)_+]\le 1\).
No bound on the forward entropy alone was used.

An equivalent condition to (3) is the following
fractional overlap, useful because no logarithmic moment
of the small likelihood tail is required.
\[
          \lim_{\theta\downarrow0}\liminf_N
                           \mathbb E_R r^\theta=1 .               \tag{4}
\]
For \(0<\theta<1\) the expectation is at most one.
To see sufficiency, on \(r\ge1\) the excess above one
is bounded by \(\theta(r-1)\) by concavity, hence
\[
 (1-e^{-\theta M}){\mathbb P}_R(r<e^{-M})
              \le 1-\mathbb E_R r^\theta+\theta .
\]
Take the cutoff upper limit, then \(M\to\infty\), then
\(\theta\downarrow0\). Conversely
\(\mathbb E_R r^\theta\ge e^{-\theta M}
(1-{\mathbb P}_R(r<e^{-M}))\).
Take the cutoff lower limit, then \(\theta\downarrow0\)
before \(M\to\infty\). This proves the equivalence.
A single nonzero overlap is insufficient. On two fair
bits let \(J\) be the mixture of the diagonal law with
weight \(1-\epsilon\) and the independent law with weight
\(\epsilon\to0\). Their product of marginals is uniform,
and \(\mathbb E_R r^\theta\to2^{\theta-1}>0\) while the
two coordinate bits violate (1).

### 4. Scope

Conditions (3)–(4) can be stronger than the binary condition.
A product of many weakly correlated coordinates can have
a uniform angle below one while its overlap at a fixed
positive exponent tends to zero. For example use independent
copies of a fixed strictly positive correlated fair bit
pair of correlation \(c\in(0,1)\). Products of the sign
basis diagonalize the conditional expectation with
multipliers \(c^j\) on degree \(j\), so the centered
norm is \(c\). The fractional overlap is a power of a
number strictly below one by strict concavity.
Thus the primary criterion is (1). There is no
scale-uniform demand on (3) or on larger node angles.
For the shortest nodes the strictly subcritical angle
of R552bs still drives propagation. A qualitative test
alone supplies no such rate.

### Checks

The local session read the following program notes.
The finite-window comparison is cited by its note ID CMV6a
on the separate review path.

```sh
git show fcfc36dee:$FBI | sed -n '128,154p'
git show 300f718e4:$FBS | sed -n '49,78p;142,158p'
```

## Not done / not checked

**GAP:** no proof of (1), (3) or (4) on the larger
Wilson bridges, nor of the shortest angular threshold.
No finite reading proves an ordered-return statement.
No measurements.

## Resume here

Test whether the short bridge angle plus quantitative
comparison of the three transfer lengths controls (1)
on larger nodes. Keep the root's repeated endpoint and
the actual normalized conditional law.
